//! Certified exact and tolerant curved B-rep solid Booleans (`Plane`, `Cylinder`, `Cone`,
//! `Sphere`, `Torus`, and `BSurface`). Zero tessellation shortcuts; every output body is
//! verified by `body_check_complete`.

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use gensolid_core::{Error, ErrorCode, Precision, Result, Tolerance, effective_tolerance};
use gensolid_geom::store::GeomStore;
use gensolid_geom::{
    BCurve, BSurface, CertifiedSsiBranch, CertifiedSsiResult, Circle, Curve, IntersectionSet, Line,
    ParamRange, Plane, Surface, SurfaceId, analytic_patch_to_bsurface, certify_nurbs_ssi,
    intersect_curve_surface_certified, intersect_surfaces_certified,
};
use gensolid_math::predicates::orient2d;
use gensolid_math::{Interval, Point2, Point3, Sign, Vec3};
use gensolid_topo::{
    Body, BodyId, BodyKind, Edge, EdgeId, Face, Fin, FinGeometry, Loop, Model, Region, Sense,
    Shell, ShellId, Vertex,
};

use crate::planar::BooleanOperation;
use crate::{body_check_complete, boundary};

fn unwrap_periodic(raw: f64, prev: Option<f64>) -> f64 {
    match prev {
        Some(p) => {
            let diff = (raw - p + PI).rem_euclid(TAU) - PI;
            p + diff
        }
        None => raw.rem_euclid(TAU),
    }
}

fn is_u_periodic(surface: &Surface) -> bool {
    matches!(
        surface,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    )
}

fn is_v_periodic(surface: &Surface) -> bool {
    matches!(surface, Surface::Torus(_))
}

fn eval_surface_pt_normal(surface: &Surface, u: f64, v: f64) -> Result<(Point3, Vec3)> {
    let d = match surface {
        Surface::Plane(s) => s.eval(u, v),
        Surface::Cylinder(s) => s.eval(u, v),
        Surface::Cone(s) => s.eval(u, v),
        Surface::Sphere(s) => s.eval(u, v),
        Surface::Torus(s) => s.eval(u, v),
        Surface::BSurface(s) => s.eval(u, v),
        _ => return Err(Error::unimplemented("procedural surface in curved Boolean")),
    };
    Ok((d.point, d.du.cross(d.dv)))
}

fn eval_curve_pt_d1(curve: &Curve, t: f64) -> (Point3, Vec3) {
    match curve {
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

fn project_uv(
    model_geom: &GeomStore,
    surface_id: Option<SurfaceId>,
    surface: &Surface,
    pt: Point3,
    prev_uv: Option<Point2>,
    p: &Precision,
) -> Result<Point2> {
    let prev_u = prev_uv.map(|q| q.x);
    let prev_v = prev_uv.map(|q| q.y);
    match surface {
        Surface::Plane(pl) => {
            let loc = pl.frame().to_local(pt);
            Ok(Point2::new(loc.x, loc.y))
        }
        Surface::Cylinder(cyl) => {
            let loc = cyl.frame().to_local(pt);
            let u = unwrap_periodic(loc.y.atan2(loc.x), prev_u);
            Ok(Point2::new(u, loc.z))
        }
        Surface::Cone(cone) => {
            let loc = cone.frame().to_local(pt);
            let u = unwrap_periodic(loc.y.atan2(loc.x), prev_u);
            Ok(Point2::new(u, loc.z))
        }
        Surface::Sphere(sph) => {
            let loc = sph.frame().to_local(pt);
            let sin_v = (loc.z / sph.radius()).clamp(-1.0, 1.0);
            let v = sin_v.asin();
            let rho = loc.x.hypot(loc.y);
            let u = if rho <= p.solver() * sph.radius() {
                prev_u.unwrap_or(0.0)
            } else {
                unwrap_periodic(loc.y.atan2(loc.x), prev_u)
            };
            Ok(Point2::new(u, v))
        }
        Surface::Torus(tor) => {
            let loc = tor.frame().to_local(pt);
            let (major, _) = tor.radii();
            let u = unwrap_periodic(loc.y.atan2(loc.x), prev_u);
            let rho = loc.x.hypot(loc.y);
            let v = unwrap_periodic(loc.z.atan2(rho - major), prev_v);
            Ok(Point2::new(u, v))
        }
        Surface::BSurface(_) => {
            if let Some(sid) = surface_id {
                let proj = model_geom.project_to_surface(sid, pt, p)?;
                Ok(Point2::new(proj.u, proj.v))
            } else {
                let mut tmp = GeomStore::default();
                let sid = tmp.add_surface(surface.clone())?;
                let proj = tmp.project_to_surface(sid, pt, p)?;
                Ok(Point2::new(proj.u, proj.v))
            }
        }
        _ => Err(Error::unimplemented(
            "procedural surface UV projection in curved Boolean",
        )),
    }
}

fn distance_to_surface_direct(
    model_geom: &GeomStore,
    surface_id: Option<SurfaceId>,
    surface: &Surface,
    pt: Point3,
    p: &Precision,
) -> Result<f64> {
    if let Some(sid) = surface_id {
        model_geom.distance_to_surface(sid, pt, p)
    } else {
        let mut tmp = GeomStore::default();
        let sid = tmp.add_surface(surface.clone())?;
        tmp.distance_to_surface(sid, pt, p)
    }
}

fn project_to_curve_direct(curve: &Curve, pt: Point3, p: &Precision) -> Result<(f64, f64)> {
    let mut tmp = GeomStore::default();
    let cid = tmp.add_curve(curve.clone())?;
    let proj = tmp.project_to_curve(cid, pt, p)?;
    Ok((proj.param, proj.distance))
}

/// Build an accurate UV `BCurve` (`z = 0`) parameterized in the **positive** direction of
/// `curve` over `range = [lo, hi]`.
fn build_pcurve_for_span(
    geom: &GeomStore,
    surface_id: Option<SurfaceId>,
    surface: &Surface,
    curve: &Curve,
    range: ParamRange,
    seed_u: Option<f64>,
    p: &Precision,
) -> Result<BCurve> {
    if let Surface::Plane(pl) = surface {
        match curve {
            Curve::Line(line) => {
                let a = pl.frame().to_local(line.eval(range.lo).point);
                let b = pl.frame().to_local(line.eval(range.hi).point);
                return boundary::line(Point3::new(a.x, a.y, 0.0), Point3::new(b.x, b.y, 0.0));
            }
            Curve::BCurve(bc)
                if (bc.range().lo - range.lo).abs() <= p.solver()
                    && (bc.range().hi - range.hi).abs() <= p.solver() =>
            {
                let pts: Vec<Point3> = bc
                    .points()
                    .iter()
                    .map(|&q| {
                        let loc = pl.frame().to_local(q);
                        Point3::new(loc.x, loc.y, 0.0)
                    })
                    .collect();
                return BCurve::new(
                    bc.degree(),
                    bc.knots().to_vec(),
                    pts,
                    bc.weights().map(|w| w.to_vec()),
                );
            }
            _ => {}
        }
    }

    let n_spans = 16usize;
    let dt = (range.hi - range.lo) / (n_spans as f64);
    let mut uv_nodes = Vec::with_capacity(n_spans + 1);
    let mut uv_tans = Vec::with_capacity(n_spans + 1);
    let mut prev: Option<Point2> = seed_u.map(|u| Point2::new(u, 0.0));

    for k in 0..=n_spans {
        let t = if k == n_spans {
            range.hi
        } else {
            range.lo + (k as f64) * dt
        };
        let (pt, d1) = eval_curve_pt_d1(curve, t);
        let uv = project_uv(geom, surface_id, surface, pt, prev, p)?;
        prev = Some(uv);
        uv_nodes.push(uv);

        // Solve least-squares `J^T J [du, dv]^T = J^T d1` for UV derivative wrt normalized s in [0, 1].
        let ds = match surface {
            Surface::Plane(s) => s.eval(uv.x, uv.y),
            Surface::Cylinder(s) => s.eval(uv.x, uv.y),
            Surface::Cone(s) => s.eval(uv.x, uv.y),
            Surface::Sphere(s) => s.eval(uv.x, uv.y),
            Surface::Torus(s) => s.eval(uv.x, uv.y),
            Surface::BSurface(s) => s.eval(uv.x, uv.y),
            _ => return Err(Error::unimplemented("procedural surface pcurve tangent")),
        };
        let c3 = d1 * (range.hi - range.lo);
        let g11 = ds.du.dot(ds.du);
        let g12 = ds.du.dot(ds.dv);
        let g22 = ds.dv.dot(ds.dv);
        let b1 = ds.du.dot(c3);
        let b2 = ds.dv.dot(c3);
        let det = g11 * g22 - g12 * g12;
        if det > p.solver() * p.solver() {
            let du = (g22 * b1 - g12 * b2) / det;
            let dv = (g11 * b2 - g12 * b1) / det;
            uv_tans.push(Point2::new(du, dv));
        } else {
            uv_tans.push(Point2::new(0.0, 0.0));
        }
    }

    // Check if UV path is a straight line segment (e.g. generator or parallel circle!).
    let u0 = uv_nodes[0];
    let u1 = uv_nodes[n_spans];
    let mut straight = true;
    for (k, node) in uv_nodes.iter().enumerate() {
        let s = (k as f64) / (n_spans as f64);
        let lin_x = u0.x + (u1.x - u0.x) * s;
        let lin_y = u0.y + (u1.y - u0.y) * s;
        if (node.x - lin_x).hypot(node.y - lin_y) > p.solver() * 10.0 {
            straight = false;
            break;
        }
    }
    if straight && (u1.x - u0.x).hypot(u1.y - u0.y) > p.solver() {
        return boundary::line(Point3::new(u0.x, u0.y, 0.0), Point3::new(u1.x, u1.y, 0.0));
    }

    // Build C1 piecewise cubic Bezier/B-spline on `[0, 1]` with `n_spans` spans (multiplicity 2 interior knots).
    let mut ctrl = Vec::with_capacity(2 * n_spans + 2);
    let mut knots = Vec::with_capacity(2 * n_spans + 6);
    knots.extend([0.0, 0.0, 0.0, 0.0]);
    let h = 1.0 / (n_spans as f64);
    ctrl.push(Point3::new(uv_nodes[0].x, uv_nodes[0].y, 0.0));
    for k in 0..n_spans {
        let p0 = uv_nodes[k];
        let p1 = uv_nodes[k + 1];
        let mut t0 = uv_tans[k];
        let mut t1 = uv_tans[k + 1];
        // Fallback finite-difference tangent near singular poles.
        if t0.x.hypot(t0.y) <= p.solver() {
            t0 = Point2::new((p1.x - p0.x) / h, (p1.y - p0.y) / h);
        }
        if t1.x.hypot(t1.y) <= p.solver() {
            t1 = Point2::new((p1.x - p0.x) / h, (p1.y - p0.y) / h);
        }
        let c1 = Point3::new(p0.x + t0.x * (h / 3.0), p0.y + t0.y * (h / 3.0), 0.0);
        let c2 = Point3::new(p1.x - t1.x * (h / 3.0), p1.y - t1.y * (h / 3.0), 0.0);
        ctrl.push(c1);
        ctrl.push(c2);
        if k + 1 < n_spans {
            let kv = ((k + 1) as f64) * h;
            knots.push(kv);
            knots.push(kv);
            // Average or exact C0 join with multiplicity 3? Wait: with multiplicity 3 interior knots,
            // every span is an exact independent cubic Hermite Bezier with zero coupling!
        }
    }
    ctrl.push(Point3::new(uv_nodes[n_spans].x, uv_nodes[n_spans].y, 0.0));

    // Use multiplicity-3 interior knots (`3 * n_spans + 1` control points) for exact Hermite interpolation.
    let mut hermite_ctrl = Vec::with_capacity(3 * n_spans + 1);
    let mut hermite_knots = Vec::with_capacity(3 * n_spans + 5);
    hermite_knots.extend([0.0, 0.0, 0.0, 0.0]);
    hermite_ctrl.push(Point3::new(uv_nodes[0].x, uv_nodes[0].y, 0.0));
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
        hermite_ctrl.push(Point3::new(
            p0.x + t0.x * (h / 3.0),
            p0.y + t0.y * (h / 3.0),
            0.0,
        ));
        hermite_ctrl.push(Point3::new(
            p1.x - t1.x * (h / 3.0),
            p1.y - t1.y * (h / 3.0),
            0.0,
        ));
        hermite_ctrl.push(Point3::new(p1.x, p1.y, 0.0));
        if k + 1 < n_spans {
            let kv = ((k + 1) as f64) * h;
            hermite_knots.extend([kv, kv, kv]);
        }
    }
    hermite_knots.extend([1.0, 1.0, 1.0, 1.0]);
    BCurve::new(3, hermite_knots, hermite_ctrl, None)
}

/// Oriented 3D/UV edge segment bounding a face loop.
#[derive(Clone, Debug)]
struct DirectedTrimEdge {
    /// Underlying carrier curve (`Line`, `Circle`, `Ellipse`, or `BCurve`).
    curve: Curve,
    /// Parameter range `[lo, hi]` on `curve` (`lo < hi` in `curve`'s positive direction!).
    range: ParamRange,
    /// `true` if this loop fin traverses `range.lo -> range.hi`, `false` if `range.hi -> range.lo`.
    forward: bool,
    /// `true` if this edge is a vertex-less closed periodic ring (`Circle` or `Ellipse` full turn).
    is_ring: bool,
    /// UV curve (`z = 0`) parameterized in the **fin's traversal direction**!
    uv_fin: BCurve,
    /// Local spatial error tolerance on this edge (if `> default_local`).
    tol: f64,
}

impl DirectedTrimEdge {
    fn start_3d(&self) -> Point3 {
        let t = if self.forward {
            self.range.lo
        } else {
            self.range.hi
        };
        eval_curve_pt_d1(&self.curve, t).0
    }

    fn end_3d(&self) -> Point3 {
        let t = if self.forward {
            self.range.hi
        } else {
            self.range.lo
        };
        eval_curve_pt_d1(&self.curve, t).0
    }

    fn mid_3d(&self) -> Point3 {
        eval_curve_pt_d1(&self.curve, 0.5 * (self.range.lo + self.range.hi)).0
    }

    fn start_uv(&self) -> Point2 {
        let p = self.uv_fin.eval(self.uv_fin.range().lo).point;
        Point2::new(p.x, p.y)
    }

    fn end_uv(&self) -> Point2 {
        let p = self.uv_fin.eval(self.uv_fin.range().hi).point;
        Point2::new(p.x, p.y)
    }

    fn reversed(&self) -> Result<Self> {
        Ok(Self {
            curve: self.curve.clone(),
            range: self.range,
            forward: !self.forward,
            is_ring: self.is_ring,
            uv_fin: self.uv_fin.reversed()?,
            tol: self.tol,
        })
    }
}

/// Extracted material-boundary face with outward normal orientation (`surface_normal * outward_sense`).
#[derive(Clone, Debug)]
struct ExtractedFace {
    surface_id: Option<SurfaceId>,
    surface: Surface,
    outward_sense: Sense,
    /// Each loop is a closed sequence of `DirectedTrimEdge`s oriented CCW around `outward_normal`
    /// (outer loops) or CW around `outward_normal` (hole loops / upper periodic ring).
    loops: Vec<Vec<DirectedTrimEdge>>,
    tol: f64,
}

fn fin_edge_param_range(
    model: &Model,
    fin_id: gensolid_topo::FinId,
    p: &Precision,
) -> Result<(ParamRange, bool, bool)> {
    let fin = model.fin(fin_id)?;
    let edge = model.edge(fin.edge)?;
    let cid = edge
        .curve
        .ok_or_else(|| Error::invalid_argument("edge has no curve"))?;
    let curve = model.geom().curve(cid)?;
    let fin_pos = fin.sense == Sense::Positive;
    if let Some(fg) = model.fin_geometry(fin_id)? {
        let mut edge_plus_t = true;
        if let (Some(sv), Some(ev)) = (edge.start, edge.end) {
            let p_sv = model.vertex(sv)?.point;
            let p_ev = model.vertex(ev)?.point;
            let c_lo = eval_curve_pt_d1(curve, fg.edge_range.lo).0;
            let c_hi = eval_curve_pt_d1(curve, fg.edge_range.hi).0;
            if p_sv.distance(c_hi) + p_ev.distance(c_lo) < p_sv.distance(c_lo) + p_ev.distance(c_hi)
            {
                edge_plus_t = false;
            }
        }
        return Ok((fg.edge_range, fin_pos, fin_pos == edge_plus_t));
    }
    let full = model.geom().curve_range(cid)?;
    let (Some(sv), Some(ev)) = (edge.start, edge.end) else {
        return Ok((full, fin_pos, fin_pos));
    };
    let mut t0 = model
        .geom()
        .project_to_curve(cid, model.vertex(sv)?.point, p)?
        .param;
    let mut t1 = model
        .geom()
        .project_to_curve(cid, model.vertex(ev)?.point, p)?
        .param;
    let mut edge_plus_t = true;
    if let Some(period) = full.period() {
        if t1 <= t0 {
            t1 += period;
        }
    } else if t0 > t1 {
        std::mem::swap(&mut t0, &mut t1);
        edge_plus_t = false;
    }
    Ok((ParamRange::bounded(t0, t1), fin_pos, fin_pos == edge_plus_t))
}

fn extract_solid_faces(model: &Model, body: BodyId) -> Result<Vec<ExtractedFace>> {
    let p = model.precision();
    let material = |shell: Option<ShellId>| -> Result<bool> {
        match shell {
            Some(s) => Ok(model.region(model.shell(s)?.region)?.solid),
            None => Ok(false),
        }
    };

    let mut out_faces = Vec::new();
    for face_id in model.body_faces(body)? {
        let face = model.face(face_id)?;
        let out = material(face.back)?;
        if out == material(face.front)? {
            continue;
        }
        let sid = face
            .surface
            .ok_or_else(|| Error::invalid_argument("face has no surface"))?;
        let surface = model.geom().surface(sid)?.clone();
        let outward_sense = if out {
            face.sense
        } else {
            face.sense.reversed()
        };

        let mut face_tol = p.default_local();
        let mut loops = Vec::new();
        for &lp_id in &face.loops {
            let mut fins = model.loop_(lp_id)?.fins.clone();
            if !out {
                fins.reverse();
            }
            let mut trim_loop = Vec::with_capacity(fins.len());
            let mut prev_end_u: Option<f64> = None;
            for &fin_id in &fins {
                let fin = model.fin(fin_id)?;
                let edge = model.edge(fin.edge)?;
                let cid = edge
                    .curve
                    .ok_or_else(|| Error::invalid_argument("edge has no curve"))?;
                let curve = model.geom().curve(cid)?.clone();
                let etol = effective_tolerance(edge.tolerance, p);
                let vtol_s = edge
                    .start
                    .and_then(|v| model.vertex(v).ok())
                    .map_or(p.default_local(), |vx| effective_tolerance(vx.tolerance, p));
                let vtol_e = edge
                    .end
                    .and_then(|v| model.vertex(v).ok())
                    .map_or(p.default_local(), |vx| effective_tolerance(vx.tolerance, p));
                let local_tol = etol.max(vtol_s).max(vtol_e);
                face_tol = face_tol.max(local_tol);

                let (erange, raw_fin_pos, raw_curve_fwd) = fin_edge_param_range(model, fin_id, p)?;
                let fin_sv_to_ev = if out { raw_fin_pos } else { !raw_fin_pos };
                let forward = if out { raw_curve_fwd } else { !raw_curve_fwd };
                let is_ring = edge.start.is_none() && edge.end.is_none();

                let mut uv_fin = if let Some(fg) = model.fin_geometry(fin_id)? {
                    if fin_sv_to_ev {
                        fg.pcurve.clone()
                    } else {
                        fg.pcurve.reversed()?
                    }
                } else {
                    let pc_pos = build_pcurve_for_span(
                        model.geom(),
                        Some(sid),
                        &surface,
                        &curve,
                        erange,
                        prev_end_u,
                        p,
                    )?;
                    if forward { pc_pos } else { pc_pos.reversed()? }
                };

                // Ensure continuous `u` unwrapping around multi-edge periodic surface loops!
                if is_u_periodic(&surface)
                    && let Some(pu) = prev_end_u
                {
                    let cur_u = uv_fin.eval(uv_fin.range().lo).point.x;
                    let shift_k = ((pu - cur_u) / TAU).round();
                    if shift_k.abs() >= 1.0 {
                        let du = shift_k * TAU;
                        let shifted: Vec<Point3> = uv_fin
                            .points()
                            .iter()
                            .map(|&q| Point3::new(q.x + du, q.y, q.z))
                            .collect();
                        uv_fin = BCurve::new(
                            uv_fin.degree(),
                            uv_fin.knots().to_vec(),
                            shifted,
                            uv_fin.weights().map(|w| w.to_vec()),
                        )?;
                    }
                }
                prev_end_u = Some(uv_fin.eval(uv_fin.range().hi).point.x);

                trim_loop.push(DirectedTrimEdge {
                    curve,
                    range: erange,
                    forward,
                    is_ring,
                    uv_fin,
                    tol: local_tol,
                });
            }
            loops.push(trim_loop);
        }

        out_faces.push(ExtractedFace {
            surface_id: Some(sid),
            surface,
            outward_sense,
            loops,
            tol: face_tol,
        });
    }
    Ok(out_faces)
}

fn sample_uv_loop(edges: &[DirectedTrimEdge], samples_per_edge: usize) -> Vec<Point2> {
    let mut poly = Vec::with_capacity(edges.len() * samples_per_edge);
    for e in edges {
        let r = e.uv_fin.range();
        let n = if e.uv_fin.degree() == 1 && e.uv_fin.points().len() == 2 {
            1
        } else {
            samples_per_edge
        };
        for k in 0..n {
            let t = r.lo + (r.hi - r.lo) * (k as f64) / (n as f64);
            let q = e.uv_fin.eval(t).point;
            poly.push(Point2::new(q.x, q.y));
        }
    }
    poly
}

fn signed_area_2d(poly: &[Point2]) -> f64 {
    if poly.len() < 3 {
        return 0.0;
    }
    let mut area = 0.0;
    for i in 0..poly.len() {
        let a = poly[i];
        let b = poly[(i + 1) % poly.len()];
        area += a.x * b.y - b.x * a.y;
    }
    0.5 * area
}

fn winding_2d_exact(pt: Point2, poly: &[Point2]) -> i32 {
    let mut winding = 0i32;
    for i in 0..poly.len() {
        let a = poly[i];
        let b = poly[(i + 1) % poly.len()];
        let ay_le = (Interval::point(a.y) - Interval::point(pt.y)).sign() != Some(Sign::Positive);
        let by_gt = (Interval::point(b.y) - Interval::point(pt.y)).sign() == Some(Sign::Positive);
        if ay_le && by_gt {
            if orient2d(a, b, pt) == Some(Sign::Positive) {
                winding += 1;
            }
        } else if !ay_le && !by_gt && orient2d(a, b, pt) == Some(Sign::Negative) {
            winding -= 1;
        }
    }
    winding
}

/// Classify whether a 3D point `pt` (already known to lie near `face.surface`) lies inside
/// (`Sign::Positive`), on the boundary of (`Sign::Zero`), or outside (`Sign::Negative`) `face`.
fn classify_point_on_face(
    geom: &GeomStore,
    face: &ExtractedFace,
    pt: Point3,
    p: &Precision,
) -> Result<Sign> {
    let tol = face.tol.max(p.default_local());
    let d_surf = distance_to_surface_direct(geom, face.surface_id, &face.surface, pt, p)?;
    if (Interval::point(d_surf) - Interval::point(tol * 2.0)).sign() == Some(Sign::Positive) {
        return Ok(Sign::Negative);
    }

    // Check distance to every 3D boundary edge of `face` first!
    for lp in &face.loops {
        for e in lp {
            let (param, dist) = project_to_curve_direct(&e.curve, pt, p)?;
            let etol = e.tol.max(tol);
            let on_span = if e.is_ring {
                true
            } else if let Some(period) = match &e.curve {
                Curve::Circle(_) | Curve::Ellipse(_) => Some(TAU),
                _ => None,
            } {
                let mut t = param.rem_euclid(period);
                if t + p.solver() < e.range.lo {
                    t += period;
                }
                t >= e.range.lo - p.angular() * 16.0 && t <= e.range.hi + p.angular() * 16.0
            } else {
                param >= e.range.lo - p.solver() * 16.0 && param <= e.range.hi + p.solver() * 16.0
            };
            if on_span
                && (Interval::point(dist) - Interval::point(etol * 1.5)).sign()
                    != Some(Sign::Positive)
            {
                return Ok(Sign::Zero);
            }
            if !e.is_ring
                && (pt.distance(e.start_3d()) <= etol * 1.5
                    || pt.distance(e.end_3d()) <= etol * 1.5)
            {
                return Ok(Sign::Zero);
            }
        }
    }

    // Closed loop-less surface (`Sphere`, `Torus`, closed `BSurface`): everywhere is strictly inside!
    if face.loops.is_empty() {
        return Ok(Sign::Positive);
    }

    let raw_uv = project_uv(geom, face.surface_id, &face.surface, pt, None, p)?;

    // Check if `face` has essential axial-wrapping loops (`|du| >= PI`) vs contractible 2D UV loops.
    let mut axial_cuts: Vec<(f64, Vec<DirectedTrimEdge>)> = Vec::new();
    let mut contractible_loops: Vec<Vec<Point2>> = Vec::new();
    for lp in &face.loops {
        let u_start = lp[0].start_uv().x;
        let u_end = lp[lp.len() - 1].end_uv().x;
        let du = u_end - u_start;
        if is_u_periodic(&face.surface) && du.abs() > PI {
            // Evaluate `v(raw_uv.x)` along this axial-wrapping loop!
            let v_at_u = eval_v_on_axial_loop(lp, raw_uv.x);
            axial_cuts.push((du.signum(), lp.clone()));
            let _ = v_at_u;
        } else {
            contractible_loops.push(sample_uv_loop(lp, 24));
        }
    }

    let sense_sign = if face.outward_sense == Sense::Positive {
        1.0
    } else {
        -1.0
    };

    if !axial_cuts.is_empty() {
        // On a u-periodic surface (`Cylinder`, `Cone`, `Sphere`), `+u * sense_sign > 0` means
        // material lies at `v > v_cut(u)`, and `< 0` means material lies at `v < v_cut(u)`!
        let mut inside_band = true;
        for (du_sign, lp) in &axial_cuts {
            let v_cut = eval_v_on_axial_loop(lp, raw_uv.x);
            if du_sign * sense_sign > 0.0 {
                if (Interval::point(raw_uv.y) - Interval::point(v_cut)).sign()
                    != Some(Sign::Positive)
                {
                    inside_band = false;
                    break;
                }
            } else if (Interval::point(v_cut) - Interval::point(raw_uv.y)).sign()
                != Some(Sign::Positive)
            {
                inside_band = false;
                break;
            }
        }
        if !inside_band {
            return Ok(Sign::Negative);
        }
        // Also check any contractible hole loops inside this band (testing shifts `-TAU, 0, +TAU`).
        for cpoly in &contractible_loops {
            for shift in [-TAU, 0.0, TAU] {
                let q = Point2::new(raw_uv.x + shift, raw_uv.y);
                let w = winding_2d_exact(q, cpoly);
                if (w as f64) * sense_sign < -0.5 {
                    return Ok(Sign::Negative);
                }
            }
        }
        return Ok(Sign::Positive);
    }

    // Purely contractible 2D UV loops (on `Plane`, `BSurface`, or a patch on `Cylinder`/`Sphere`/`Torus`):
    let mut total_winding = 0i32;
    let shifts: &[f64] = if is_u_periodic(&face.surface) {
        &[-TAU, 0.0, TAU]
    } else {
        &[0.0]
    };
    let v_shifts: &[f64] = if is_v_periodic(&face.surface) {
        &[-TAU, 0.0, TAU]
    } else {
        &[0.0]
    };
    for cpoly in &contractible_loops {
        for &su in shifts {
            for &sv in v_shifts {
                let q = Point2::new(raw_uv.x + su, raw_uv.y + sv);
                total_winding += winding_2d_exact(q, cpoly);
            }
        }
    }
    // Recall for `outward_sense == Negative`, `extract_solid_faces` oriented `fins` CCW around
    // `outward_normal = -surface_normal`, so in `(u, v)` an outer loop has `winding == -1`!
    let effective = (total_winding as f64) * sense_sign;
    if effective > 0.5 {
        Ok(Sign::Positive)
    } else {
        Ok(Sign::Negative)
    }
}

fn eval_v_on_axial_loop(lp: &[DirectedTrimEdge], target_u: f64) -> f64 {
    let poly = sample_uv_loop(lp, 32);
    if poly.is_empty() {
        return 0.0;
    }
    let mut best_v = poly[0].y;
    let mut best_du = f64::INFINITY;
    for i in 0..poly.len() {
        let a = poly[i];
        let b = poly[(i + 1) % poly.len()];
        for shift in [-TAU, 0.0, TAU] {
            let ua = a.x + shift;
            let ub = b.x + shift;
            let lo = ua.min(ub);
            let hi = ua.max(ub);
            if target_u >= lo && target_u <= hi {
                let span = ub - ua;
                let frac = if span.abs() > 1.0 - 0.999_999_999 {
                    (target_u - ua) / span
                } else {
                    0.5
                };
                return a.y + (b.y - a.y) * frac.clamp(0.0, 1.0);
            }
            let d = (ua - target_u).abs();
            if d < best_du {
                best_du = d;
                best_v = a.y;
            }
        }
    }
    best_v
}

/// Certified ray-parity point-in-solid classification (`Sign::Positive` inside,
/// `Sign::Zero` on boundary, `Sign::Negative` outside) with zero tessellation.
fn point_in_solid(
    geom: &GeomStore,
    faces: &[ExtractedFace],
    q: Point3,
    p: &Precision,
) -> Result<(Sign, Option<Vec3>)> {
    for face in faces {
        if classify_point_on_face(geom, face, q, p)? != Sign::Negative {
            let uv = project_uv(geom, face.surface_id, &face.surface, q, None, p)?;
            let (_, mut n) = eval_surface_pt_normal(&face.surface, uv.x, uv.y)?;
            if face.outward_sense == Sense::Negative {
                n = -n;
            }
            let unit_n = n.normalized(0.0);
            return Ok((Sign::Zero, unit_n));
        }
    }

    let ray_dirs = [
        Vec3::new(
            0.534_522_483_824_848_8,
            0.267_261_241_912_424_4,
            0.801_783_725_737_273_2,
        ),
        Vec3::new(
            -0.371_390_676_354_103_7,
            0.742_781_352_708_207_4,
            0.557_086_014_531_155_6,
        ),
        Vec3::new(
            0.688_247_201_611_685_2,
            -0.688_247_201_611_685_2,
            0.229_415_733_870_561_74,
        ),
        Vec3::new(
            -0.182_574_185_835_055_36,
            -0.365_148_371_670_110_7,
            0.912_870_929_175_276_9,
        ),
        Vec3::new(
            0.801_783_725_737_273_2,
            0.534_522_483_824_848_8,
            -0.267_261_241_912_424_4,
        ),
        Vec3::new(
            -0.617_213_399_848_367_6,
            -0.154_303_349_962_091_9,
            -0.771_516_749_810_459_5,
        ),
        Vec3::new(
            0.294_085_848_837_523_1,
            -0.882_257_546_512_569_3,
            -0.367_607_311_046_903_9,
        ),
        Vec3::new(
            -0.832_050_294_337_843_7,
            0.443_760_156_980_183_3,
            -0.332_820_117_735_137_5,
        ),
        Vec3::new(
            0.140_028_008_402_800_97,
            0.924_184_855_458_486_5,
            -0.354_070_821_247_081_9,
        ),
    ];

    let mut votes_in = 0usize;
    let mut votes_out = 0usize;

    'ray_loop: for &raw_dir in &ray_dirs {
        let line = Line::new(q, raw_dir, p)?;
        let dir = line.direction();
        let ray_curve = Curve::Line(line);
        let mut hit_params: Vec<f64> = Vec::new();

        for face in faces {
            let set = intersect_curve_surface_certified(&ray_curve, &face.surface, p)?;
            match set {
                IntersectionSet::Empty => {}
                IntersectionSet::Curves(_) | IntersectionSet::Overlap => {
                    continue 'ray_loop;
                }
                IntersectionSet::Points(pts) => {
                    for hp in pts {
                        let t = (hp - q).dot(dir);
                        if (Interval::point(t) + Interval::point(face.tol * 2.0)).sign()
                            == Some(Sign::Negative)
                        {
                            continue;
                        }
                        match classify_point_on_face(geom, face, hp, p)? {
                            Sign::Negative => {}
                            Sign::Zero => continue 'ray_loop,
                            Sign::Positive => {
                                if t <= face.tol * 2.0 {
                                    continue 'ray_loop;
                                }
                                let uv =
                                    project_uv(geom, face.surface_id, &face.surface, hp, None, p)?;
                                let (_, n_raw) = eval_surface_pt_normal(&face.surface, uv.x, uv.y)?;
                                let n_len = n_raw.length();
                                if n_len <= p.solver()
                                    || n_raw.dot(dir).abs() <= n_len * p.angular() * 64.0
                                {
                                    continue 'ray_loop;
                                }
                                if !hit_params
                                    .iter()
                                    .any(|&prev_t| (prev_t - t).abs() <= face.tol * 4.0)
                                {
                                    hit_params.push(t);
                                }
                            }
                        }
                    }
                }
            }
        }

        if hit_params.len() % 2 == 1 {
            votes_in += 1;
        } else {
            votes_out += 1;
        }
        if votes_in >= 2 && votes_out == 0 {
            return Ok((Sign::Positive, None));
        }
        if votes_out >= 2 && votes_in == 0 {
            return Ok((Sign::Negative, None));
        }
    }

    if votes_in > votes_out && votes_in >= 2 {
        Ok((Sign::Positive, None))
    } else if votes_out > votes_in && votes_out >= 2 {
        Ok((Sign::Negative, None))
    } else {
        Err(Error::unimplemented(
            "curved solid ray-parity classification unresolved",
        ))
    }
}

fn face_uv_bounds(face: &ExtractedFace) -> (ParamRange, ParamRange) {
    if face.loops.is_empty() {
        return match &face.surface {
            Surface::Sphere(_) => (
                ParamRange::FULL_TURN,
                ParamRange::bounded(-FRAC_PI_2, FRAC_PI_2),
            ),
            Surface::Torus(_) => (ParamRange::FULL_TURN, ParamRange::FULL_TURN),
            Surface::BSurface(bs) => bs.ranges(),
            _ => (ParamRange::FULL_TURN, ParamRange::bounded(-10.0, 10.0)),
        };
    }
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for lp in &face.loops {
        for q in sample_uv_loop(lp, 16) {
            u_min = u_min.min(q.x);
            u_max = u_max.max(q.x);
            v_min = v_min.min(q.y);
            v_max = v_max.max(q.y);
        }
    }
    if is_u_periodic(&face.surface) {
        u_min = 0.0;
        u_max = TAU;
    }
    if matches!(&face.surface, Surface::Sphere(_)) && face.loops.len() == 1 {
        // Polar cap on sphere: extend `v` to pole!
        let du = face.loops[0].last().map_or(0.0, |e| e.end_uv().x) - face.loops[0][0].start_uv().x;
        let sense_sign = if face.outward_sense == Sense::Positive {
            1.0
        } else {
            -1.0
        };
        if du.abs() > PI {
            if du * sense_sign > 0.0 {
                v_max = FRAC_PI_2;
            } else {
                v_min = -FRAC_PI_2;
            }
        }
    }
    (
        ParamRange::bounded(u_min, u_max.max(u_min + 1.0)),
        ParamRange::bounded(v_min, v_max.max(v_min + 1.0)),
    )
}

fn plane_patch_to_bsurface(pl: &Plane, ur: ParamRange, vr: ParamRange) -> Result<BSurface> {
    let margin_u = (ur.hi - ur.lo) * 0.1 + 0.5;
    let margin_v = (vr.hi - vr.lo) * 0.1 + 0.5;
    let u0 = ur.lo - margin_u;
    let u1 = ur.hi + margin_u;
    let v0 = vr.lo - margin_v;
    let v1 = vr.hi + margin_v;
    BSurface::new(
        1,
        1,
        vec![u0, u0, u1, u1],
        vec![v0, v0, v1, v1],
        2,
        2,
        vec![
            pl.eval(u0, v0).point,
            pl.eval(u0, v1).point,
            pl.eval(u1, v0).point,
            pl.eval(u1, v1).point,
        ],
        None,
    )
}

fn intersect_face_carriers(
    fa: &ExtractedFace,
    fb: &ExtractedFace,
    p: &Precision,
) -> Result<CertifiedSsiResult> {
    match intersect_surfaces_certified(&fa.surface, &fb.surface, None, p) {
        Ok(res) => return Ok(res),
        Err(e) if e.code() != ErrorCode::Unimplemented => return Err(e),
        Err(_) => {}
    }

    // Fallback when one surface is `BSurface` and the other is bounded analytic:
    let (ura, vra) = face_uv_bounds(fa);
    let (urb, vrb) = face_uv_bounds(fb);
    let bsa = match &fa.surface {
        Surface::BSurface(s) => s.clone(),
        Surface::Plane(pl) => plane_patch_to_bsurface(pl, ura, vra)?,
        other => analytic_patch_to_bsurface(other, ura, vra, p)?,
    };
    let bsb = match &fb.surface {
        Surface::BSurface(s) => s.clone(),
        Surface::Plane(pl) => plane_patch_to_bsurface(pl, urb, vrb)?,
        other => analytic_patch_to_bsurface(other, urb, vrb, p)?,
    };
    certify_nurbs_ssi(&bsa, &bsb, None, p)
}

#[derive(Clone, Debug)]
struct FaceCut {
    edges: Vec<DirectedTrimEdge>,
    closed: bool,
}

fn body_extent_radius(faces: &[ExtractedFace]) -> f64 {
    let mut r_max = 10.0_f64;
    for f in faces {
        for lp in &f.loops {
            for e in lp {
                for pt in [e.start_3d(), e.mid_3d(), e.end_3d()] {
                    let r = pt.x.hypot(pt.y).hypot(pt.z);
                    if r.is_finite() {
                        r_max = r_max.max(r);
                    }
                }
            }
        }
        match &f.surface {
            Surface::Sphere(s) => {
                let o = s.frame().origin();
                r_max = r_max.max(o.x.hypot(o.y).hypot(o.z) + s.radius() * 2.0);
            }
            Surface::Torus(t) => {
                let o = t.frame().origin();
                let (maj, min) = t.radii();
                r_max = r_max.max(o.x.hypot(o.y).hypot(o.z) + (maj + min) * 2.0);
            }
            _ => {}
        }
    }
    r_max * 2.0 + 4.0
}

/// Convert a bounded span `[t0, t1]` of `branch` on `target_face` into one or two
/// `DirectedTrimEdge`s (splitting closed `BCurve` loops at `t_mid = 0.5` so no clamped
/// `BCurve` edge ever has `start == end`).
fn make_cut_edges_on_face(
    geom: &GeomStore,
    target_face: &ExtractedFace,
    curve: &Curve,
    span: ParamRange,
    is_full_closed: bool,
    error_bound: f64,
    p: &Precision,
) -> Result<Vec<DirectedTrimEdge>> {
    let local_tol = (error_bound * 2.5).max(p.default_local());
    match curve {
        Curve::Circle(_) | Curve::Ellipse(_) if is_full_closed => {
            let pcurve = build_pcurve_for_span(
                geom,
                target_face.surface_id,
                &target_face.surface,
                curve,
                ParamRange::FULL_TURN,
                None,
                p,
            )?;
            Ok(vec![DirectedTrimEdge {
                curve: curve.clone(),
                range: ParamRange::FULL_TURN,
                forward: true,
                is_ring: true,
                uv_fin: pcurve,
                tol: local_tol,
            }])
        }
        Curve::BCurve(bc) if is_full_closed => {
            let r = bc.range();
            let t_mid = 0.5 * (r.lo + r.hi);
            let c1 = bc.trim([r.lo, t_mid])?;
            let c2 = bc.trim([t_mid, r.hi])?;
            let pc1 = build_pcurve_for_span(
                geom,
                target_face.surface_id,
                &target_face.surface,
                &Curve::BCurve(c1.clone()),
                c1.range(),
                None,
                p,
            )?;
            let end_u1 = pc1.eval(pc1.range().hi).point.x;
            let pc2 = build_pcurve_for_span(
                geom,
                target_face.surface_id,
                &target_face.surface,
                &Curve::BCurve(c2.clone()),
                c2.range(),
                Some(end_u1),
                p,
            )?;
            Ok(vec![
                DirectedTrimEdge {
                    curve: Curve::BCurve(c1.clone()),
                    range: c1.range(),
                    forward: true,
                    is_ring: false,
                    uv_fin: pc1,
                    tol: local_tol,
                },
                DirectedTrimEdge {
                    curve: Curve::BCurve(c2.clone()),
                    range: c2.range(),
                    forward: true,
                    is_ring: false,
                    uv_fin: pc2,
                    tol: local_tol,
                },
            ])
        }
        Curve::BCurve(bc) => {
            let trimmed = if (span.lo - bc.range().lo).abs() <= p.solver()
                && (span.hi - bc.range().hi).abs() <= p.solver()
            {
                bc.clone()
            } else {
                bc.trim([span.lo, span.hi])?
            };
            let pc = build_pcurve_for_span(
                geom,
                target_face.surface_id,
                &target_face.surface,
                &Curve::BCurve(trimmed.clone()),
                trimmed.range(),
                None,
                p,
            )?;
            Ok(vec![DirectedTrimEdge {
                curve: Curve::BCurve(trimmed.clone()),
                range: trimmed.range(),
                forward: true,
                is_ring: false,
                uv_fin: pc,
                tol: local_tol,
            }])
        }
        Curve::Line(line) => {
            let p0 = line.eval(span.lo).point;
            let p1 = line.eval(span.hi).point;
            let seg = Line::through(p0, p1, p)?;
            let r = ParamRange::bounded(0.0, seg.closest_param(p1));
            let c = Curve::Line(seg);
            let pc = build_pcurve_for_span(
                geom,
                target_face.surface_id,
                &target_face.surface,
                &c,
                r,
                None,
                p,
            )?;
            Ok(vec![DirectedTrimEdge {
                curve: c,
                range: r,
                forward: true,
                is_ring: false,
                uv_fin: pc,
                tol: local_tol,
            }])
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let pc = build_pcurve_for_span(
                geom,
                target_face.surface_id,
                &target_face.surface,
                curve,
                span,
                None,
                p,
            )?;
            Ok(vec![DirectedTrimEdge {
                curve: curve.clone(),
                range: span,
                forward: true,
                is_ring: false,
                uv_fin: pc,
                tol: local_tol,
            }])
        }
        _ => Err(Error::unimplemented("procedural curve in curved Boolean")),
    }
}

/// Clip an SSI branch `branch` against all surfaces of `faces_a` and `faces_b` so every
/// active span on `fa` (`idx_a`) and `fb` (`idx_b`) is extracted accurately.
#[allow(clippy::too_many_arguments)]
fn clip_branch_to_face_pair(
    geom: &GeomStore,
    faces_a: &[ExtractedFace],
    idx_a: usize,
    faces_b: &[ExtractedFace],
    idx_b: usize,
    branch: &CertifiedSsiBranch,
    bound_radius: f64,
    cuts_a: &mut Vec<FaceCut>,
    cuts_b: &mut Vec<FaceCut>,
    p: &Precision,
) -> Result<()> {
    let fa = &faces_a[idx_a];
    let fb = &faces_b[idx_b];
    let curve = &branch.curve;

    let (base_lo, base_hi, periodic) = match curve {
        Curve::Line(line) => {
            let o_dist = line
                .origin()
                .x
                .hypot(line.origin().y)
                .hypot(line.origin().z);
            let b = o_dist + bound_radius;
            (-b, b, false)
        }
        Curve::Circle(_) | Curve::Ellipse(_) => (0.0, TAU, true),
        Curve::BCurve(bc) => (bc.range().lo, bc.range().hi, branch.closed),
        _ => return Err(Error::unimplemented("procedural curve in curved Boolean")),
    };

    let mut split_ts = vec![base_lo, base_hi];

    // Intersect `curve` with all other surfaces of `faces_a` and `faces_b` to capture
    // every exact boundary-crossing parameter!
    for (i, f) in faces_a.iter().enumerate() {
        if i == idx_a {
            continue;
        }
        if let Ok(IntersectionSet::Points(pts)) =
            intersect_curve_surface_certified(curve, &f.surface, p)
        {
            for pt in pts {
                if let Ok((t_raw, dist)) = project_to_curve_direct(curve, pt, p)
                    && dist <= (branch.error_bound + f.tol + p.linear()) * 4.0
                {
                    let t = if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                        t_raw.rem_euclid(TAU)
                    } else {
                        t_raw
                    };
                    if t >= base_lo - p.solver() && t <= base_hi + p.solver() {
                        split_ts.push(t.clamp(base_lo, base_hi));
                    }
                }
            }
        }
    }
    for (j, g) in faces_b.iter().enumerate() {
        if j == idx_b {
            continue;
        }
        if let Ok(IntersectionSet::Points(pts)) =
            intersect_curve_surface_certified(curve, &g.surface, p)
        {
            for pt in pts {
                if let Ok((t_raw, dist)) = project_to_curve_direct(curve, pt, p)
                    && dist <= (branch.error_bound + g.tol + p.linear()) * 4.0
                {
                    let t = if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                        t_raw.rem_euclid(TAU)
                    } else {
                        t_raw
                    };
                    if t >= base_lo - p.solver() && t <= base_hi + p.solver() {
                        split_ts.push(t.clamp(base_lo, base_hi));
                    }
                }
            }
        }
    }

    split_ts.sort_by(|a, b| a.total_cmp(b));
    let mut unique_ts: Vec<f64> = Vec::with_capacity(split_ts.len());
    let param_tol = p.angular() * 64.0;
    let half_span = 0.5 * (base_hi - base_lo);
    for t in split_ts {
        if let Some(&last) = unique_ts.last() {
            let p_last = eval_curve_pt_d1(curve, last).0;
            let p_cur = eval_curve_pt_d1(curve, t).0;
            if (t - last).abs() <= param_tol
                || ((t - last).abs() < half_span
                    && p_last.distance(p_cur) <= (branch.error_bound + p.default_local()) * 2.0)
            {
                continue;
            }
        }
        unique_ts.push(t);
    }

    if unique_ts.len() < 2 {
        return Ok(());
    }

    // Classify each elementary span `(unique_ts[k], unique_ts[k + 1])` on `fa` and `fb`.
    // A span cuts `fa` iff `mid` is `Sign::Positive` on `fa` and `!= Sign::Negative` on `fb`!
    for (for_a, target_face, other_face, out_cuts) in
        [(true, fa, fb, cuts_a), (false, fb, fa, cuts_b)]
    {
        let _ = for_a;
        let n_seg = unique_ts.len() - 1;
        let mut active = vec![false; n_seg];
        for k in 0..n_seg {
            let tm = 0.5 * (unique_ts[k] + unique_ts[k + 1]);
            let pm = eval_curve_pt_d1(curve, tm).0;
            let sa = classify_point_on_face(geom, target_face, pm, p)?;
            let sb = classify_point_on_face(geom, other_face, pm, p)?;
            if sa == Sign::Positive && sb != Sign::Negative {
                active[k] = true;
            }
        }

        if active.iter().all(|&x| x) && periodic {
            // Verify that none of the interior split points actually touch `target_face`'s boundary!
            let mut touches_boundary = false;
            for &tk in &unique_ts[1..unique_ts.len() - 1] {
                let pk = eval_curve_pt_d1(curve, tk).0;
                if classify_point_on_face(geom, target_face, pk, p)? == Sign::Zero {
                    touches_boundary = true;
                    break;
                }
            }
            if !touches_boundary {
                let edges = make_cut_edges_on_face(
                    geom,
                    target_face,
                    curve,
                    ParamRange::bounded(base_lo, base_hi),
                    true,
                    branch.error_bound,
                    p,
                )?;
                out_cuts.push(FaceCut {
                    edges,
                    closed: true,
                });
                continue;
            }
        }

        // Merge consecutive `active` spans whose join point `unique_ts[k]` is strictly inside `target_face`!
        let mut runs: Vec<(f64, f64)> = Vec::new();
        let mut idx = 0usize;
        while idx < n_seg {
            if !active[idx] {
                idx += 1;
                continue;
            }
            let start_t = unique_ts[idx];
            let mut end_t = unique_ts[idx + 1];
            idx += 1;
            while idx < n_seg && active[idx] {
                let join_pt = eval_curve_pt_d1(curve, end_t).0;
                if classify_point_on_face(geom, target_face, join_pt, p)? != Sign::Positive {
                    break;
                }
                end_t = unique_ts[idx + 1];
                idx += 1;
            }
            runs.push((start_t, end_t));
        }

        // If `periodic` (`Circle`/`Ellipse`/`closed BCurve`) and both first & last runs touch
        // `base_lo` / `base_hi` while `C(base_lo)` is strictly inside `target_face`, merge wrap-around!
        if periodic
            && runs.len() >= 2
            && (runs[0].0 - base_lo).abs() <= param_tol
            && (runs.last().map_or(0.0, |r| r.1) - base_hi).abs() <= param_tol
        {
            let seam_pt = eval_curve_pt_d1(curve, base_lo).0;
            if classify_point_on_face(geom, target_face, seam_pt, p)? == Sign::Positive
                && matches!(curve, Curve::Circle(_) | Curve::Ellipse(_))
            {
                let first_run = runs.remove(0);
                if let Some(last_run) = runs.last_mut() {
                    last_run.1 = first_run.1 + TAU;
                }
            }
        }

        for (t0, t1) in runs {
            let p0 = eval_curve_pt_d1(curve, t0).0;
            let p1 = eval_curve_pt_d1(curve, t1).0;
            let closed_run = p0.distance(p1) <= (branch.error_bound + p.default_local()) * 2.0
                && (t1 - t0) > param_tol * 4.0;
            let edges = make_cut_edges_on_face(
                geom,
                target_face,
                curve,
                ParamRange::bounded(t0, t1),
                closed_run,
                branch.error_bound,
                p,
            )?;
            out_cuts.push(FaceCut {
                edges,
                closed: closed_run,
            });
        }
    }
    Ok(())
}

/// Inject boundary edges of `other_face` onto `target_face` when their carriers `Overlap`
/// (e.g. flush cylinder cap on planar block face).
#[allow(clippy::too_many_arguments)]
fn inject_overlap_cuts(
    geom: &GeomStore,
    all_target: &[ExtractedFace],
    idx_target: usize,
    all_other: &[ExtractedFace],
    idx_other: usize,
    bound_radius: f64,
    cuts_target: &mut Vec<FaceCut>,
    cuts_other: &mut Vec<FaceCut>,
    p: &Precision,
) -> Result<()> {
    for (t_faces, t_idx, o_faces, o_idx, out) in [
        (
            all_target,
            idx_target,
            all_other,
            idx_other,
            &mut *cuts_target,
        ),
        (
            all_other,
            idx_other,
            all_target,
            idx_target,
            &mut *cuts_other,
        ),
    ] {
        for lp in &o_faces[o_idx].loops {
            for e in lp {
                let br = CertifiedSsiBranch {
                    curve: e.curve.clone(),
                    first_uv: None,
                    second_uv: None,
                    closed: e.is_ring,
                    error_bound: e.tol,
                };
                let mut dummy = Vec::new();
                clip_branch_to_face_pair(
                    geom,
                    t_faces,
                    t_idx,
                    o_faces,
                    o_idx,
                    &br,
                    bound_radius,
                    out,
                    &mut dummy,
                    p,
                )?;
            }
        }
    }
    Ok(())
}

fn deduplicate_face_cuts(cuts: Vec<FaceCut>, p: &Precision) -> Vec<FaceCut> {
    let mut unique: Vec<FaceCut> = Vec::new();
    for cut in cuts {
        let sample_pts: Vec<Point3> = cut.edges.iter().map(DirectedTrimEdge::mid_3d).collect();
        let dup = unique.iter().any(|u| {
            if u.closed != cut.closed || u.edges.len() != cut.edges.len() {
                return false;
            }
            sample_pts.iter().all(|&q| {
                u.edges
                    .iter()
                    .any(|ue| ue.mid_3d().distance(q) <= (ue.tol + p.linear()) * 4.0)
            })
        });
        if !dup {
            unique.push(cut);
        }
    }
    unique
}

/// Chain open `FaceCut` segments (such as NURBS SSI branches split across a `u = 0 / 2π` seam)
/// that connect head-to-tail strictly inside `face` into `closed = true` loops with continuous
/// unwrapped `(u, v)` `uv_fin`s.
fn chain_interior_closed_cuts(
    geom: &GeomStore,
    face: &ExtractedFace,
    cuts: Vec<FaceCut>,
    p: &Precision,
) -> Result<Vec<FaceCut>> {
    let mut out: Vec<FaceCut> = Vec::new();
    let mut open_segs: Vec<Vec<DirectedTrimEdge>> = Vec::new();
    for c in cuts {
        if c.closed {
            out.push(c);
        } else if !c.edges.is_empty() {
            open_segs.push(c.edges);
        }
    }
    if open_segs.len() < 2 {
        for edges in open_segs {
            out.push(FaceCut {
                edges,
                closed: false,
            });
        }
        return Ok(out);
    }

    let mut used = vec![false; open_segs.len()];
    for seed in 0..open_segs.len() {
        if used[seed] {
            continue;
        }
        let s0 = open_segs[seed][0].start_3d();
        let e0 = open_segs[seed].last().map_or(s0, DirectedTrimEdge::end_3d);
        // Only try chaining into an interior closed loop if both endpoints lie strictly inside `face`!
        if classify_point_on_face(geom, face, s0, p)? != Sign::Positive
            || classify_point_on_face(geom, face, e0, p)? != Sign::Positive
        {
            continue;
        }

        let mut chain_indices = vec![(seed, false)];
        let mut cur_end = e0;
        let mut cur_tol = open_segs[seed].last().map_or(p.default_local(), |e| e.tol);
        let mut closed_cycle = false;

        for _ in 0..open_segs.len() {
            let mut found_next = None;
            for cand in 0..open_segs.len() {
                if cand == seed || used[cand] || chain_indices.iter().any(|&(idx, _)| idx == cand) {
                    continue;
                }
                let cs = open_segs[cand][0].start_3d();
                let ce = open_segs[cand].last().map_or(cs, DirectedTrimEdge::end_3d);
                let ctol = open_segs[cand][0].tol.max(cur_tol);
                let weld = (ctol + p.default_local()) * 3.0;
                if cur_end.distance(cs) <= weld {
                    found_next = Some((cand, false, ce, ctol));
                    break;
                }
                if cur_end.distance(ce) <= weld {
                    found_next = Some((cand, true, cs, ctol));
                    break;
                }
            }
            let Some((nxt_idx, rev, nxt_end, nxt_tol)) = found_next else {
                break;
            };
            if classify_point_on_face(geom, face, nxt_end, p)? != Sign::Positive {
                break;
            }
            chain_indices.push((nxt_idx, rev));
            cur_end = nxt_end;
            cur_tol = nxt_tol;
            let close_weld = (cur_tol.max(open_segs[seed][0].tol) + p.default_local()) * 3.0;
            if cur_end.distance(s0) <= close_weld {
                closed_cycle = true;
                break;
            }
        }

        if closed_cycle {
            let mut merged_edges: Vec<DirectedTrimEdge> = Vec::new();
            for &(idx, rev) in &chain_indices {
                used[idx] = true;
                let seg = if rev {
                    reverse_loop(&open_segs[idx])?
                } else {
                    open_segs[idx].clone()
                };
                for mut edge in seg {
                    if let Some(prev) = merged_edges.last() {
                        let prev_uv = prev.end_uv();
                        let cur_uv = edge.start_uv();
                        let du = if is_u_periodic(&face.surface) {
                            ((prev_uv.x - cur_uv.x) / TAU).round() * TAU
                        } else {
                            0.0
                        };
                        let dv = if is_v_periodic(&face.surface) {
                            ((prev_uv.y - cur_uv.y) / TAU).round() * TAU
                        } else {
                            0.0
                        };
                        if du.abs() >= 1.0 || dv.abs() >= 1.0 {
                            let shifted_pts: Vec<Point3> = edge
                                .uv_fin
                                .points()
                                .iter()
                                .map(|&q| Point3::new(q.x + du, q.y + dv, q.z))
                                .collect();
                            edge.uv_fin = BCurve::new(
                                edge.uv_fin.degree(),
                                edge.uv_fin.knots().to_vec(),
                                shifted_pts,
                                edge.uv_fin.weights().map(|w| w.to_vec()),
                            )?;
                        }
                    }
                    merged_edges.push(edge);
                }
            }
            out.push(FaceCut {
                edges: merged_edges,
                closed: true,
            });
        }
    }

    for (idx, edges) in open_segs.into_iter().enumerate() {
        if !used[idx] {
            out.push(FaceCut {
                edges,
                closed: false,
            });
        }
    }
    Ok(out)
}

fn reverse_loop(lp: &[DirectedTrimEdge]) -> Result<Vec<DirectedTrimEdge>> {
    lp.iter()
        .rev()
        .map(DirectedTrimEdge::reversed)
        .collect::<Result<Vec<_>>>()
}

fn reverse_face(face: &ExtractedFace) -> Result<ExtractedFace> {
    let mut rev_loops = Vec::with_capacity(face.loops.len());
    for lp in &face.loops {
        rev_loops.push(reverse_loop(lp)?);
    }
    Ok(ExtractedFace {
        surface_id: None,
        surface: face.surface.clone(),
        outward_sense: face.outward_sense.reversed(),
        loops: rev_loops,
        tol: face.tol,
    })
}

fn shift_loop_u(lp: &[DirectedTrimEdge], du: f64) -> Result<Vec<DirectedTrimEdge>> {
    if du.abs() < 1.0 {
        return Ok(lp.to_vec());
    }
    let mut out = Vec::with_capacity(lp.len());
    for e in lp {
        let shifted_pts: Vec<Point3> = e
            .uv_fin
            .points()
            .iter()
            .map(|&q| Point3::new(q.x + du, q.y, q.z))
            .collect();
        let uv_fin = BCurve::new(
            e.uv_fin.degree(),
            e.uv_fin.knots().to_vec(),
            shifted_pts,
            e.uv_fin.weights().map(|w| w.to_vec()),
        )?;
        out.push(DirectedTrimEdge {
            curve: e.curve.clone(),
            range: e.range,
            forward: e.forward,
            is_ring: e.is_ring,
            uv_fin,
            tol: e.tol,
        });
    }
    Ok(out)
}

/// Orient a contractible closed loop so its 2D `(u, v)` signed area has the same sign as
/// `sense_sign` (`+1` for `Sense::Positive`, `-1` for `Sense::Negative`), i.e., outer-loop CCW
/// around `outward_normal`.
fn normalize_contractible_outer(
    lp: &[DirectedTrimEdge],
    sense_sign: f64,
) -> Result<Vec<DirectedTrimEdge>> {
    let poly = sample_uv_loop(lp, 24);
    let area = signed_area_2d(&poly);
    if area * sense_sign >= 0.0 {
        Ok(lp.to_vec())
    } else {
        reverse_loop(lp)
    }
}

/// Orient an axial-wrapping loop (`|du| > PI`) so `du * sense_sign > 0` (meaning material lies
/// at `v > v_loop`!).
fn normalize_axial_lower(
    lp: &[DirectedTrimEdge],
    sense_sign: f64,
) -> Result<Vec<DirectedTrimEdge>> {
    let du = lp.last().map_or(0.0, |e| e.end_uv().x) - lp[0].start_uv().x;
    if du * sense_sign > 0.0 {
        Ok(lp.to_vec())
    } else {
        reverse_loop(lp)
    }
}

/// Split a single edge `e` at 3D points `split_pts` lying strictly in its interior.
fn split_trim_edge_at_points(
    geom: &GeomStore,
    face: &ExtractedFace,
    e: &DirectedTrimEdge,
    split_pts: &[Point3],
    p: &Precision,
) -> Result<Vec<DirectedTrimEdge>> {
    let tol = e.tol.max(p.default_local()) * 2.5;
    let mut interior_params: Vec<f64> = Vec::new();

    for &q in split_pts {
        if !e.is_ring && (q.distance(e.start_3d()) <= tol || q.distance(e.end_3d()) <= tol) {
            continue;
        }
        if let Ok((raw_t, dist)) = project_to_curve_direct(&e.curve, q, p)
            && dist <= tol
        {
            let mut t = raw_t;
            if matches!(&e.curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                t = t.rem_euclid(TAU);
                if t + p.angular() * 16.0 < e.range.lo {
                    t += TAU;
                }
            }
            if t > e.range.lo + p.solver() * 16.0 && t < e.range.hi - p.solver() * 16.0 {
                let pt_on_c = eval_curve_pt_d1(&e.curve, t).0;
                if e.is_ring
                    || (pt_on_c.distance(e.start_3d()) > tol && pt_on_c.distance(e.end_3d()) > tol)
                {
                    interior_params.push(t);
                }
            }
        }
    }

    if interior_params.is_empty() {
        return Ok(vec![e.clone()]);
    }

    interior_params.sort_by(|a, b| a.total_cmp(b));
    let mut unique_t: Vec<f64> = Vec::new();
    for t in interior_params {
        if unique_t.last().is_none_or(|&prev| {
            eval_curve_pt_d1(&e.curve, prev)
                .0
                .distance(eval_curve_pt_d1(&e.curve, t).0)
                > tol
        }) {
            unique_t.push(t);
        }
    }

    // If `e` is a periodic ring and only ONE split point landed on it, add the antipodal point
    // so neither resulting arc edge has `start == end`!
    if e.is_ring && unique_t.len() == 1 {
        let anti = (unique_t[0] + PI).rem_euclid(TAU);
        unique_t.push(anti);
        unique_t.sort_by(|a, b| a.total_cmp(b));
    }

    let mut spans = Vec::new();
    if e.is_ring {
        for k in 0..unique_t.len() {
            let t0 = unique_t[k];
            let t1 = if k + 1 < unique_t.len() {
                unique_t[k + 1]
            } else {
                unique_t[0] + TAU
            };
            spans.push(ParamRange::bounded(t0, t1));
        }
    } else {
        let mut all_t = vec![e.range.lo];
        all_t.extend(unique_t);
        all_t.push(e.range.hi);
        for pair in all_t.windows(2) {
            spans.push(ParamRange::bounded(pair[0], pair[1]));
        }
    }

    let mut sub_edges = Vec::with_capacity(spans.len());
    let mut seed_u = Some(e.uv_fin.eval(e.uv_fin.range().lo).point.x);
    for sp in spans {
        let sub_curve = match &e.curve {
            Curve::Line(line) => {
                let p0 = line.eval(sp.lo).point;
                let p1 = line.eval(sp.hi).point;
                let seg = Line::through(p0, p1, p)?;
                let r = ParamRange::bounded(0.0, seg.closest_param(p1));
                let pc = build_pcurve_for_span(
                    geom,
                    face.surface_id,
                    &face.surface,
                    &Curve::Line(seg),
                    r,
                    seed_u,
                    p,
                )?;
                seed_u = Some(pc.eval(pc.range().hi).point.x);
                DirectedTrimEdge {
                    curve: Curve::Line(seg),
                    range: r,
                    forward: e.forward,
                    is_ring: false,
                    uv_fin: if e.forward { pc } else { pc.reversed()? },
                    tol: e.tol,
                }
            }
            Curve::BCurve(bc) => {
                let sub_bc = bc.trim([sp.lo, sp.hi])?;
                let r = sub_bc.range();
                let pc = build_pcurve_for_span(
                    geom,
                    face.surface_id,
                    &face.surface,
                    &Curve::BCurve(sub_bc.clone()),
                    r,
                    seed_u,
                    p,
                )?;
                seed_u = Some(pc.eval(pc.range().hi).point.x);
                DirectedTrimEdge {
                    curve: Curve::BCurve(sub_bc),
                    range: r,
                    forward: e.forward,
                    is_ring: false,
                    uv_fin: if e.forward { pc } else { pc.reversed()? },
                    tol: e.tol,
                }
            }
            Curve::Circle(_) | Curve::Ellipse(_) => {
                let pc = build_pcurve_for_span(
                    geom,
                    face.surface_id,
                    &face.surface,
                    &e.curve,
                    sp,
                    seed_u,
                    p,
                )?;
                seed_u = Some(pc.eval(pc.range().hi).point.x);
                DirectedTrimEdge {
                    curve: e.curve.clone(),
                    range: sp,
                    forward: e.forward,
                    is_ring: false,
                    uv_fin: if e.forward { pc } else { pc.reversed()? },
                    tol: e.tol,
                }
            }
            _ => {
                return Err(Error::unimplemented(
                    "procedural curve split in curved Boolean",
                ));
            }
        };
        sub_edges.push(sub_curve);
    }

    if !e.forward {
        sub_edges.reverse();
    }
    Ok(sub_edges)
}

/// Subdivide `face` by all `cuts` lying on it into elementary `ExtractedFace` patches.
fn subdivide_face(
    geom: &GeomStore,
    face: &ExtractedFace,
    cuts: &[FaceCut],
    p: &Precision,
) -> Result<Vec<ExtractedFace>> {
    if cuts.is_empty() {
        return Ok(vec![face.clone()]);
    }

    let sense_sign = if face.outward_sense == Sense::Positive {
        1.0
    } else {
        -1.0
    };

    let all_closed = cuts.iter().all(|c| c.closed);
    if all_closed {
        return subdivide_face_closed_loops(face, cuts, sense_sign, p);
    }

    // Tier 3: Open boundary-crossing cuts (plus any closed cuts) — 2D UV planar-graph cycle extraction!
    subdivide_face_open_arrangement(geom, face, cuts, sense_sign, p)
}

fn subdivide_face_closed_loops(
    face: &ExtractedFace,
    cuts: &[FaceCut],
    sense_sign: f64,
    p: &Precision,
) -> Result<Vec<ExtractedFace>> {
    let _ = p;
    let mut axial_loops: Vec<Vec<DirectedTrimEdge>> = Vec::new();
    let mut contractible_outers: Vec<Vec<DirectedTrimEdge>> = Vec::new();
    let mut base_outers: Vec<Vec<DirectedTrimEdge>> = Vec::new();
    let mut base_holes: Vec<Vec<DirectedTrimEdge>> = Vec::new();

    for lp in &face.loops {
        let du = lp.last().map_or(0.0, |e| e.end_uv().x) - lp[0].start_uv().x;
        if is_u_periodic(&face.surface) && du.abs() > PI {
            axial_loops.push(lp.clone());
        } else {
            let poly = sample_uv_loop(lp, 24);
            if signed_area_2d(&poly) * sense_sign >= 0.0 {
                base_outers.push(lp.clone());
            } else {
                base_holes.push(lp.clone());
            }
        }
    }

    for cut in cuts {
        let du = cut.edges.last().map_or(0.0, |e| e.end_uv().x) - cut.edges[0].start_uv().x;
        if is_u_periodic(&face.surface) && du.abs() > PI {
            axial_loops.push(normalize_axial_lower(&cut.edges, sense_sign)?);
        } else {
            let mut norm = normalize_contractible_outer(&cut.edges, sense_sign)?;
            // Center periodic `u` in `[0, TAU)` so containment checks align cleanly!
            if is_u_periodic(&face.surface) {
                let poly = sample_uv_loop(&norm, 16);
                let mean_u = poly.iter().map(|q| q.x).sum::<f64>() / (poly.len().max(1) as f64);
                let k = (mean_u / TAU).floor();
                if k.abs() >= 1.0 {
                    norm = shift_loop_u(&norm, -k * TAU)?;
                }
            }
            contractible_outers.push(norm);
        }
    }

    let max_tol = cuts
        .iter()
        .flat_map(|c| c.edges.iter().map(|e| e.tol))
        .fold(face.tol, f64::max);

    // Sub-case A: Periodic surface with axial-wrapping cuts (`Cylinder`, `Cone`, `Sphere`)!
    if is_u_periodic(&face.surface)
        && (!axial_loops.is_empty()
            || face.loops.is_empty() && axial_loops.is_empty() && !contractible_outers.is_empty())
    {
        if !axial_loops.is_empty() {
            // Sort all axial boundary/cut loops by `v` at `u = 0.37`!
            let mut tagged: Vec<(f64, bool, Vec<DirectedTrimEdge>)> = Vec::new();
            // Distinguish original boundary rings from interior cuts:
            let orig_count = face
                .loops
                .iter()
                .filter(|lp| {
                    (lp.last().map_or(0.0, |e| e.end_uv().x) - lp[0].start_uv().x).abs() > PI
                })
                .count();
            for (idx, lp) in axial_loops.into_iter().enumerate() {
                let v_ref = eval_v_on_axial_loop(&lp, 0.37);
                let is_orig = idx < orig_count;
                let lower_oriented = normalize_axial_lower(&lp, sense_sign)?;
                tagged.push((v_ref, is_orig, lower_oriented));
            }
            tagged.sort_by(|a, b| a.0.total_cmp(&b.0));

            type RingBand = (
                Option<Vec<DirectedTrimEdge>>,
                Option<Vec<DirectedTrimEdge>>,
                f64,
                f64,
            );
            let mut bands: Vec<RingBand> = Vec::new();

            // On a loop-less `Sphere`, add south polar cap below lowest cut and north polar cap above highest cut!
            if matches!(&face.surface, Surface::Sphere(_)) && orig_count == 0 {
                let first_upper = reverse_loop(&tagged[0].2)?;
                bands.push((None, Some(first_upper), -FRAC_PI_2, tagged[0].0));
            }
            for pair in tagged.windows(2) {
                let lower = pair[0].2.clone();
                let upper = reverse_loop(&pair[1].2)?;
                bands.push((Some(lower), Some(upper), pair[0].0, pair[1].0));
            }
            if matches!(&face.surface, Surface::Sphere(_)) && orig_count == 0 {
                let last_idx = tagged.len() - 1;
                let last_lower = tagged[last_idx].2.clone();
                bands.push((Some(last_lower), None, tagged[last_idx].0, FRAC_PI_2));
            }

            let mut out_faces = Vec::new();
            // Attach any contractible hole loops to whichever axial band contains them, plus emit their inner disks!
            for (b_lo, b_hi, v0, v1) in bands {
                let mut band_loops = Vec::new();
                if let Some(l) = b_lo {
                    band_loops.push(l);
                }
                if let Some(u) = b_hi {
                    band_loops.push(u);
                }
                for hole in &base_holes {
                    let hp = sample_uv_loop(hole, 8);
                    if !hp.is_empty() && hp[0].y > v0 && hp[0].y < v1 {
                        band_loops.push(hole.clone());
                    }
                }
                for c_out in &contractible_outers {
                    let cp = sample_uv_loop(c_out, 8);
                    if !cp.is_empty() && cp[0].y > v0 && cp[0].y < v1 {
                        band_loops.push(reverse_loop(c_out)?);
                    }
                }
                out_faces.push(ExtractedFace {
                    surface_id: face.surface_id,
                    surface: face.surface.clone(),
                    outward_sense: face.outward_sense,
                    loops: band_loops,
                    tol: max_tol,
                });
            }
            for c_out in &contractible_outers {
                out_faces.push(ExtractedFace {
                    surface_id: face.surface_id,
                    surface: face.surface.clone(),
                    outward_sense: face.outward_sense,
                    loops: vec![c_out.clone()],
                    tol: max_tol,
                });
            }
            return Ok(out_faces);
        }

        // Loop-less closed surface (`Sphere` or `Torus`) with contractible hole loops only!
        let mut perforated_loops = Vec::with_capacity(contractible_outers.len());
        let mut out_faces = Vec::with_capacity(contractible_outers.len() + 1);
        for c_out in &contractible_outers {
            perforated_loops.push(reverse_loop(c_out)?);
            out_faces.push(ExtractedFace {
                surface_id: face.surface_id,
                surface: face.surface.clone(),
                outward_sense: face.outward_sense,
                loops: vec![c_out.clone()],
                tol: max_tol,
            });
        }
        out_faces.push(ExtractedFace {
            surface_id: face.surface_id,
            surface: face.surface.clone(),
            outward_sense: face.outward_sense,
            loops: perforated_loops,
            tol: max_tol,
        });
        return Ok(out_faces);
    }

    // Sub-case B: 2D contractible loop containment hierarchy (on `Plane`, `BSurface`, or patch)!
    // Collect all outer-oriented candidate rings: `base_outers` + `contractible_outers`, plus `base_holes` reversed to outer!
    #[derive(Clone)]
    struct RingNode {
        outer_lp: Vec<DirectedTrimEdge>,
        poly: Vec<Point2>,
        abs_area: f64,
        is_original_hole: bool,
    }

    let mut nodes = Vec::new();
    for lp in &base_outers {
        let poly = sample_uv_loop(lp, 24);
        nodes.push(RingNode {
            outer_lp: lp.clone(),
            abs_area: signed_area_2d(&poly).abs(),
            poly,
            is_original_hole: false,
        });
    }
    for hole in &base_holes {
        let as_outer = reverse_loop(hole)?;
        let poly = sample_uv_loop(&as_outer, 24);
        nodes.push(RingNode {
            outer_lp: as_outer,
            abs_area: signed_area_2d(&poly).abs(),
            poly,
            is_original_hole: true,
        });
    }
    for c_out in &contractible_outers {
        let poly = sample_uv_loop(c_out, 24);
        nodes.push(RingNode {
            outer_lp: c_out.clone(),
            abs_area: signed_area_2d(&poly).abs(),
            poly,
            is_original_hole: false,
        });
    }

    // Sort descending by `abs_area` so enclosing parents always precede children!
    nodes.sort_by(|a, b| b.abs_area.total_cmp(&a.abs_area));

    let n = nodes.len();
    let mut parent = vec![None::<usize>; n];
    let mut depth = vec![0usize; n];
    for i in 0..n {
        if nodes[i].poly.is_empty() {
            continue;
        }
        let test_pt = nodes[i].poly[0];
        // Find smallest-area ancestor `j < i` containing `test_pt`:
        for j in (0..i).rev() {
            if winding_2d_exact(test_pt, &nodes[j].poly) != 0 {
                parent[i] = Some(j);
                depth[i] = depth[j] + 1;
                break;
            }
        }
    }

    let mut out_faces = Vec::new();
    for i in 0..n {
        // Regions inside an original hole of `face` are NOT part of `face`!
        if nodes[i].is_original_hole {
            continue;
        }
        // Check if any ancestor is `is_original_hole` without an intervening `base_outer`:
        let mut cur = parent[i];
        let mut inside_orig_hole = false;
        while let Some(p_idx) = cur {
            if nodes[p_idx].is_original_hole {
                inside_orig_hole = true;
                break;
            }
            cur = parent[p_idx];
        }
        if inside_orig_hole {
            continue;
        }

        let mut region_loops = vec![nodes[i].outer_lp.clone()];
        for j in (i + 1)..n {
            if parent[j] == Some(i) {
                region_loops.push(reverse_loop(&nodes[j].outer_lp)?);
            }
        }
        let _ = depth[i];
        out_faces.push(ExtractedFace {
            surface_id: face.surface_id,
            surface: face.surface.clone(),
            outward_sense: face.outward_sense,
            loops: region_loops,
            tol: max_tol,
        });
    }

    Ok(out_faces)
}

fn uv_departure_angle(e: &DirectedTrimEdge) -> f64 {
    let r = e.uv_fin.range();
    let d0 = e.uv_fin.eval(r.lo);
    if d0.d1.x.hypot(d0.d1.y) > 1.0 - 0.999_999 {
        return d0.d1.y.atan2(d0.d1.x);
    }
    let dt = (r.hi - r.lo) * 0.05;
    let p1 = e.uv_fin.eval(r.lo + dt).point;
    (p1.y - d0.point.y).atan2(p1.x - d0.point.x)
}

fn uv_reverse_arrival_angle(e: &DirectedTrimEdge) -> f64 {
    let r = e.uv_fin.range();
    let d1 = e.uv_fin.eval(r.hi);
    if d1.d1.x.hypot(d1.d1.y) > 1.0 - 0.999_999 {
        return (-d1.d1.y).atan2(-d1.d1.x);
    }
    let dt = (r.hi - r.lo) * 0.05;
    let p0 = e.uv_fin.eval(r.hi - dt).point;
    (p0.y - d1.point.y).atan2(p0.x - d1.point.x)
}

fn unwrap_face_for_open_arrangement(
    geom: &GeomStore,
    face: &ExtractedFace,
    cuts: &[FaceCut],
    p: &Precision,
) -> Result<(Vec<Vec<DirectedTrimEdge>>, Option<f64>)> {
    if !is_u_periodic(&face.surface) {
        return Ok((face.loops.clone(), None));
    }

    // Check if `face` is an axial band on `Cylinder` or `Cone` bounded by 2 periodic rings.
    let all_axial = !face.loops.is_empty()
        && face
            .loops
            .iter()
            .all(|lp| (lp.last().map_or(0.0, |e| e.end_uv().x) - lp[0].start_uv().x).abs() > PI);
    if !all_axial || face.loops.len() != 2 {
        return Ok((face.loops.clone(), None));
    }

    // Choose a seam angle `u_seam` maximally separated from all cut endpoint `u` angles!
    let mut used_angles: Vec<f64> = Vec::new();
    for c in cuts {
        for e in &c.edges {
            if !e.is_ring {
                for pt in [e.start_3d(), e.end_3d()] {
                    let uv = project_uv(geom, face.surface_id, &face.surface, pt, None, p)?;
                    used_angles.push(uv.x.rem_euclid(TAU));
                }
            }
        }
    }
    used_angles.sort_by(|a, b| a.total_cmp(b));
    let u_seam = if used_angles.is_empty() {
        0.123_456_7
    } else {
        let mut best_gap = -1.0;
        let mut best_mid = 0.0;
        for i in 0..used_angles.len() {
            let a = used_angles[i];
            let b = if i + 1 < used_angles.len() {
                used_angles[i + 1]
            } else {
                used_angles[0] + TAU
            };
            let gap = b - a;
            if gap > best_gap {
                best_gap = gap;
                best_mid = (a + 0.5 * gap).rem_euclid(TAU);
            }
        }
        best_mid
    };

    // Unwrap `[u_seam, u_seam + TAU] x [v_lo, v_hi]` on `Cylinder` or `Cone` using an exact
    // 3D generator `Line` at `u = u_seam`!
    let sense_sign = if face.outward_sense == Sense::Positive {
        1.0
    } else {
        -1.0
    };
    let mut ring_a = normalize_axial_lower(&face.loops[0], 1.0)?;
    let mut ring_b = normalize_axial_lower(&face.loops[1], 1.0)?;
    let va = eval_v_on_axial_loop(&ring_a, u_seam);
    let vb = eval_v_on_axial_loop(&ring_b, u_seam);
    let (v_lo, v_hi, bot_ring, top_ring) = if va <= vb {
        (va, vb, &mut ring_a, &mut ring_b)
    } else {
        (vb, va, &mut ring_b, &mut ring_a)
    };

    let p_bot = eval_surface_pt_normal(&face.surface, u_seam, v_lo)?.0;
    let p_top = eval_surface_pt_normal(&face.surface, u_seam, v_hi)?.0;
    let gen_curve = match &face.surface {
        Surface::Cylinder(_) | Surface::Cone(_) => {
            let l = Line::through(p_bot, p_top, p)?;
            let r = ParamRange::bounded(0.0, l.closest_param(p_top));
            (Curve::Line(l), r)
        }
        Surface::Sphere(sph) => {
            let f = sph.frame();
            let (su, cu) = u_seam.sin_cos();
            let radial = f.x() * cu + f.y() * su;
            let cf = gensolid_math::Frame::new(f.origin(), radial.cross(f.z()), radial, p)?;
            let circ = Circle::new(cf, sph.radius(), p)?;
            (Curve::Circle(circ), ParamRange::bounded(v_lo, v_hi))
        }
        _ => {
            return Err(Error::unimplemented(
                "open-chord periodic unwrap on general torus",
            ));
        }
    };

    let t_bot = project_to_curve_direct(&bot_ring[0].curve, p_bot, p)?
        .0
        .rem_euclid(TAU);
    let t_top = project_to_curve_direct(&top_ring[0].curve, p_top, p)?
        .0
        .rem_euclid(TAU);
    let mk_half = |ring_e: &DirectedTrimEdge,
                   t0: f64,
                   t1: f64,
                   u0: f64,
                   u1: f64,
                   v_const: f64|
     -> Result<DirectedTrimEdge> {
        let pc_pos = boundary::line(Point3::new(u0, v_const, 0.0), Point3::new(u1, v_const, 0.0))?;
        Ok(DirectedTrimEdge {
            curve: ring_e.curve.clone(),
            range: ParamRange::bounded(t0, t1),
            forward: true,
            is_ring: false,
            uv_fin: pc_pos,
            tol: ring_e.tol,
        })
    };
    let bot_ccw = vec![
        mk_half(&bot_ring[0], t_bot, t_bot + PI, u_seam, u_seam + PI, v_lo)?,
        mk_half(
            &bot_ring[0],
            t_bot + PI,
            t_bot + TAU,
            u_seam + PI,
            u_seam + TAU,
            v_lo,
        )?,
    ];
    let top_cw = vec![
        mk_half(
            &top_ring[0],
            t_top + PI,
            t_top + TAU,
            u_seam + PI,
            u_seam + TAU,
            v_hi,
        )?
        .reversed()?,
        mk_half(&top_ring[0], t_top, t_top + PI, u_seam, u_seam + PI, v_hi)?.reversed()?,
    ];

    let right_seam = DirectedTrimEdge {
        curve: gen_curve.0.clone(),
        range: gen_curve.1,
        forward: true,
        is_ring: false,
        uv_fin: boundary::line(
            Point3::new(u_seam + TAU, v_lo, 0.0),
            Point3::new(u_seam + TAU, v_hi, 0.0),
        )?,
        tol: face.tol,
    };
    let left_seam = DirectedTrimEdge {
        curve: gen_curve.0,
        range: gen_curve.1,
        forward: false,
        is_ring: false,
        uv_fin: boundary::line(
            Point3::new(u_seam, v_hi, 0.0),
            Point3::new(u_seam, v_lo, 0.0),
        )?,
        tol: face.tol,
    };

    let mut rect_loop = Vec::new();
    rect_loop.extend(bot_ccw);
    rect_loop.push(right_seam);
    rect_loop.extend(top_cw);
    rect_loop.push(left_seam);
    if sense_sign < 0.0 {
        rect_loop = reverse_loop(&rect_loop)?;
    }
    Ok((vec![rect_loop], Some(u_seam)))
}

fn rebase_edge_u_into_sheet(e: &DirectedTrimEdge, u_seam: f64) -> Result<DirectedTrimEdge> {
    let r = e.uv_fin.range();
    let mid_u = e.uv_fin.eval(0.5 * (r.lo + r.hi)).point.x;
    let k = ((mid_u - u_seam) / TAU).floor();
    if k.abs() < 1.0 {
        return Ok(e.clone());
    }
    let du = -k * TAU;
    let pts: Vec<Point3> = e
        .uv_fin
        .points()
        .iter()
        .map(|&q| Point3::new(q.x + du, q.y, q.z))
        .collect();
    let uv_fin = BCurve::new(
        e.uv_fin.degree(),
        e.uv_fin.knots().to_vec(),
        pts,
        e.uv_fin.weights().map(|w| w.to_vec()),
    )?;
    Ok(DirectedTrimEdge {
        curve: e.curve.clone(),
        range: e.range,
        forward: e.forward,
        is_ring: e.is_ring,
        uv_fin,
        tol: e.tol,
    })
}

fn subdivide_face_open_arrangement(
    geom: &GeomStore,
    face: &ExtractedFace,
    cuts: &[FaceCut],
    sense_sign: f64,
    p: &Precision,
) -> Result<Vec<ExtractedFace>> {
    let (base_loops_raw, opt_seam) = unwrap_face_for_open_arrangement(geom, face, cuts, p)?;

    // Work in positive CCW 2D UV orientation (`sense_sign < 0` is reversed before and after!).
    let mut ccw_boundary_loops = Vec::with_capacity(base_loops_raw.len());
    for lp in &base_loops_raw {
        if sense_sign >= 0.0 {
            ccw_boundary_loops.push(lp.clone());
        } else {
            ccw_boundary_loops.push(reverse_loop(lp)?);
        }
    }

    // Separate interior closed cuts from open chord cuts!
    let mut open_cut_edges: Vec<DirectedTrimEdge> = Vec::new();
    let mut closed_cuts: Vec<FaceCut> = Vec::new();
    for c in cuts {
        if c.closed {
            closed_cuts.push(c.clone());
        } else {
            for e in &c.edges {
                let rebased = match opt_seam {
                    Some(us) => rebase_edge_u_into_sheet(e, us)?,
                    None => e.clone(),
                };
                open_cut_edges.push(rebased);
            }
        }
    }

    // Collect all 3D split points from open cut endpoints & boundary vertices!
    let mut split_pts_3d: Vec<Point3> = Vec::new();
    for e in &open_cut_edges {
        if !e.is_ring {
            split_pts_3d.push(e.start_3d());
            split_pts_3d.push(e.end_3d());
        }
    }
    for lp in &ccw_boundary_loops {
        for e in lp {
            if !e.is_ring {
                split_pts_3d.push(e.start_3d());
                split_pts_3d.push(e.end_3d());
            }
        }
    }

    let max_tol = cuts
        .iter()
        .flat_map(|c| c.edges.iter().map(|e| e.tol))
        .fold(face.tol, f64::max);
    let weld_uv_tol = p.solver() * 64.0;
    let weld_3d_tol = max_tol * 3.0;

    // Split all boundary edges and open cut edges at `split_pts_3d`:
    let mut directed_half_edges: Vec<DirectedTrimEdge> = Vec::new();
    for lp in &ccw_boundary_loops {
        for e in lp {
            let parts = split_trim_edge_at_points(geom, face, e, &split_pts_3d, p)?;
            for mut pe in parts {
                if let Some(us) = opt_seam {
                    pe = rebase_edge_u_into_sheet(&pe, us)?;
                }
                directed_half_edges.push(pe);
            }
        }
    }
    for e in &open_cut_edges {
        let parts = split_trim_edge_at_points(geom, face, e, &split_pts_3d, p)?;
        for mut pe in parts {
            if let Some(us) = opt_seam {
                pe = rebase_edge_u_into_sheet(&pe, us)?;
            }
            let rev = pe.reversed()?;
            directed_half_edges.push(pe);
            directed_half_edges.push(rev);
        }
    }

    // Build 2D UV vertices (`(Point2, Point3)` — note periodic seam left `u = u_seam` and right
    // `u = u_seam + TAU` have DIFFERENT 2D UV `x`, so they stay distinct in the 2D planar graph!).
    let mut uv_verts: Vec<(Point2, Point3)> = Vec::new();
    let find_or_insert_uv_vert =
        |verts: &mut Vec<(Point2, Point3)>, uv: Point2, p3: Point3| -> usize {
            for (idx, &(v_uv, v_p3)) in verts.iter().enumerate() {
                if v_p3.distance(p3) <= weld_3d_tol
                    && (!is_u_periodic(&face.surface) || (v_uv.x - uv.x).abs() < PI)
                {
                    return idx;
                }
                if (v_uv.x - uv.x).hypot(v_uv.y - uv.y) <= weld_uv_tol {
                    return idx;
                }
            }
            verts.push((uv, p3));
            verts.len() - 1
        };

    let mut he_from = Vec::with_capacity(directed_half_edges.len());
    let mut he_to = Vec::with_capacity(directed_half_edges.len());
    for he in &directed_half_edges {
        let s_idx = find_or_insert_uv_vert(&mut uv_verts, he.start_uv(), he.start_3d());
        let e_idx = find_or_insert_uv_vert(&mut uv_verts, he.end_uv(), he.end_3d());
        he_from.push(s_idx);
        he_to.push(e_idx);
    }

    let mut outgoing: Vec<Vec<(f64, usize)>> = vec![Vec::new(); uv_verts.len()];
    for (he_idx, he) in directed_half_edges.iter().enumerate() {
        let ang = uv_departure_angle(he);
        outgoing[he_from[he_idx]].push((ang, he_idx));
    }
    // Sort outgoing half-edges CCW by departure angle `(-PI, PI]`.
    for list in &mut outgoing {
        list.sort_by(|a, b| a.0.total_cmp(&b.0));
    }

    let mut visited = vec![false; directed_half_edges.len()];
    let mut sub_faces = Vec::new();

    for start_he in 0..directed_half_edges.len() {
        if visited[start_he] {
            continue;
        }
        let mut cycle_indices = Vec::new();
        let mut cur = start_he;
        let mut closed_ok = false;
        for _ in 0..=directed_half_edges.len() {
            if visited[cur] {
                closed_ok = cur == start_he;
                break;
            }
            visited[cur] = true;
            cycle_indices.push(cur);
            let v_arr = he_to[cur];
            let outs = &outgoing[v_arr];
            if outs.is_empty() {
                break;
            }
            let rev_ang = uv_reverse_arrival_angle(&directed_half_edges[cur]);
            // Pick the first outgoing half-edge strictly CLOCKWISE from `rev_ang` (largest angle `< rev_ang`, wrapping to last)!
            let mut chosen = None;
            for &(o_ang, o_he) in outs.iter().rev() {
                // Skip immediate backtrack onto the exact opposite twin of the same curve!
                let is_backtrack = he_to[o_he] == he_from[cur]
                    && directed_half_edges[o_he]
                        .mid_3d()
                        .distance(directed_half_edges[cur].mid_3d())
                        <= weld_3d_tol;
                if is_backtrack && outs.len() > 1 {
                    continue;
                }
                if o_ang < rev_ang - 1.0 * p.angular() {
                    chosen = Some(o_he);
                    break;
                }
            }
            if chosen.is_none() {
                for &(_, o_he) in outs.iter().rev() {
                    let is_backtrack = he_to[o_he] == he_from[cur]
                        && directed_half_edges[o_he]
                            .mid_3d()
                            .distance(directed_half_edges[cur].mid_3d())
                            <= weld_3d_tol;
                    if is_backtrack && outs.len() > 1 {
                        continue;
                    }
                    chosen = Some(o_he);
                    break;
                }
            }
            let Some(next_he) = chosen.or_else(|| outs.first().map(|x| x.1)) else {
                break;
            };
            cur = next_he;
            if cur == start_he {
                closed_ok = true;
                break;
            }
        }

        if !closed_ok || cycle_indices.is_empty() {
            continue;
        }
        let mut cycle_edges: Vec<DirectedTrimEdge> = cycle_indices
            .iter()
            .map(|&i| directed_half_edges[i].clone())
            .collect();
        let poly = sample_uv_loop(&cycle_edges, 24);
        if signed_area_2d(&poly) <= p.solver() * p.solver() {
            continue;
        }
        if sense_sign < 0.0 {
            cycle_edges = reverse_loop(&cycle_edges)?;
        }
        let base_sub = ExtractedFace {
            surface_id: face.surface_id,
            surface: face.surface.clone(),
            outward_sense: face.outward_sense,
            loops: vec![cycle_edges],
            tol: max_tol,
        };
        if closed_cuts.is_empty() {
            sub_faces.push(base_sub);
        } else {
            // Apply any closed interior hole cuts falling inside `base_sub`!
            let active_closed: Vec<FaceCut> = closed_cuts
                .iter()
                .filter(|cc| {
                    let m = cc.edges[0].mid_3d();
                    classify_point_on_face(geom, &base_sub, m, p).unwrap_or(Sign::Negative)
                        == Sign::Positive
                })
                .cloned()
                .collect();
            sub_faces.extend(subdivide_face_closed_loops(
                &base_sub,
                &active_closed,
                sense_sign,
                p,
            )?);
        }
    }

    if sub_faces.is_empty() {
        return Err(Error::unimplemented(
            "2D UV open-chord arrangement produced no valid sub-faces",
        ));
    }
    Ok(sub_faces)
}

/// Find a strictly interior 3D sample point (and outward normal) on `sub_face`.
fn sample_face_interior_3d(
    geom: &GeomStore,
    sub_face: &ExtractedFace,
    p: &Precision,
) -> Result<(Point3, Vec3)> {
    let eval_with_normal = |u: f64, v: f64| -> Result<(Point3, Vec3)> {
        let (pt, mut n) = eval_surface_pt_normal(&sub_face.surface, u, v)?;
        if sub_face.outward_sense == Sense::Negative {
            n = -n;
        }
        let n_unit = n
            .normalized(0.0)
            .ok_or_else(|| Error::degenerate("singular surface normal at sample point"))?;
        Ok((pt, n_unit))
    };

    if sub_face.loops.is_empty() {
        return eval_with_normal(0.71, 0.29);
    }

    // Check for axial-bounded periodic bands (`Cylinder`, `Cone`, `Sphere` polar cap / band):
    let axial_count = sub_face
        .loops
        .iter()
        .filter(|lp| {
            is_u_periodic(&sub_face.surface)
                && (lp.last().map_or(0.0, |e| e.end_uv().x) - lp[0].start_uv().x).abs() > PI
        })
        .count();

    if axial_count > 0 {
        for k in 0..16 {
            let u_try = 0.23 + (k as f64) * (TAU / 16.0);
            let mut v_lo = -FRAC_PI_2 * 0.92;
            let mut v_hi = FRAC_PI_2 * 0.92;
            let sense_sign = if sub_face.outward_sense == Sense::Positive {
                1.0
            } else {
                -1.0
            };
            let mut v_cuts = Vec::new();
            for lp in &sub_face.loops {
                let du = lp.last().map_or(0.0, |e| e.end_uv().x) - lp[0].start_uv().x;
                if du.abs() > PI {
                    let vc = eval_v_on_axial_loop(lp, u_try);
                    v_cuts.push((du * sense_sign > 0.0, vc));
                }
            }
            if v_cuts.len() >= 2 {
                v_lo = v_cuts[0].1.min(v_cuts[1].1);
                v_hi = v_cuts[0].1.max(v_cuts[1].1);
            } else if v_cuts.len() == 1 {
                if v_cuts[0].0 {
                    v_lo = v_cuts[0].1;
                } else {
                    v_hi = v_cuts[0].1;
                }
            }
            for frac in [0.5, 0.31, 0.69, 0.19, 0.81] {
                let v_try = v_lo + (v_hi - v_lo) * frac;
                if let Ok((pt, n)) = eval_with_normal(u_try, v_try)
                    && classify_point_on_face(geom, sub_face, pt, p)? == Sign::Positive
                {
                    return Ok((pt, n));
                }
            }
        }
    }

    // General 2D UV polygon scanline / grid search!
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for lp in &sub_face.loops {
        for q in sample_uv_loop(lp, 24) {
            u_min = u_min.min(q.x);
            u_max = u_max.max(q.x);
            v_min = v_min.min(q.y);
            v_max = v_max.max(q.y);
        }
    }
    if !u_min.is_finite() || !v_min.is_finite() {
        return eval_with_normal(0.5, 0.5);
    }

    // Try centroid first, then a 15x15 staggered interior grid!
    let uc = 0.5 * (u_min + u_max);
    let vc = 0.5 * (v_min + v_max);
    if let Ok((pt, n)) = eval_with_normal(uc, vc)
        && classify_point_on_face(geom, sub_face, pt, p)? == Sign::Positive
    {
        return Ok((pt, n));
    }

    for iy in 1..16 {
        let fy = (iy as f64) / 16.0;
        let v_try = v_min + (v_max - v_min) * fy;
        for ix in 1..16 {
            let fx = (ix as f64 + 0.37 * ((iy % 2) as f64)) / 16.5;
            let u_try = u_min + (u_max - u_min) * fx;
            if let Ok((pt, n)) = eval_with_normal(u_try, v_try)
                && classify_point_on_face(geom, sub_face, pt, p)? == Sign::Positive
            {
                return Ok((pt, n));
            }
        }
    }

    Err(Error::unimplemented(
        "could not locate a certified interior sample point on trimmed sub-face",
    ))
}

fn edges_match_3d(a: &DirectedTrimEdge, b: &DirectedTrimEdge, p: &Precision) -> bool {
    if a.is_ring != b.is_ring {
        return false;
    }
    let tol = (a.tol.max(b.tol) + p.default_local()) * 2.5;
    if a.is_ring {
        for frac in [0.0, 0.31, 0.67] {
            let ta = a.range.lo + (a.range.hi - a.range.lo) * frac;
            let qa = eval_curve_pt_d1(&a.curve, ta).0;
            if let Ok((_, dist)) = project_to_curve_direct(&b.curve, qa, p) {
                if dist > tol {
                    return false;
                }
            } else {
                return false;
            }
        }
        true
    } else {
        let same_dir =
            a.start_3d().distance(b.start_3d()) <= tol && a.end_3d().distance(b.end_3d()) <= tol;
        let opp_dir =
            a.start_3d().distance(b.end_3d()) <= tol && a.end_3d().distance(b.start_3d()) <= tol;
        if !same_dir && !opp_dir {
            return false;
        }
        a.mid_3d().distance(b.mid_3d()) <= tol * 1.5
    }
}

fn is_shell_outward(
    geom: &GeomStore,
    shell_faces: &[ExtractedFace],
    p: &Precision,
) -> Result<bool> {
    let (sample_pt, n_out) = sample_face_interior_3d(geom, &shell_faces[0], p)?;
    for scale in [0.02, 0.005, 0.1, 0.001] {
        let q_minus = sample_pt - n_out * scale;
        let q_plus = sample_pt + n_out * scale;
        if let (Ok((s_minus, _)), Ok((s_plus, _))) = (
            point_in_solid(geom, shell_faces, q_minus, p),
            point_in_solid(geom, shell_faces, q_plus, p),
        ) && s_minus != Sign::Zero
            && s_plus != Sign::Zero
            && s_minus != s_plus
        {
            return Ok(s_minus == Sign::Positive);
        }
    }
    Ok(true)
}

struct SharedBoundedEdge {
    edge_id: EdgeId,
    v_start: usize,
    v_end: usize,
    mid_3d: Point3,
    curve: Curve,
    range: ParamRange,
    tol: f64,
    uses: usize,
}

struct SharedRingEdge {
    edge_id: EdgeId,
    curve: Curve,
    sample_pts: [Point3; 3],
    tol: f64,
    uses: usize,
}

fn populate_shell_faces_into_body(
    m: &mut Model,
    front_shell: ShellId,
    back_shell: ShellId,
    faces: &[ExtractedFace],
    p: &Precision,
) -> Result<()> {
    let mut raw = m.raw();
    let mut vertices_3d: Vec<(Point3, f64, gensolid_topo::VertexId)> = Vec::new();

    let mut bounded_edges: Vec<SharedBoundedEdge> = Vec::new();
    let mut ring_edges: Vec<SharedRingEdge> = Vec::new();

    for fdata in faces {
        let sid = raw.geom_mut().add_surface(fdata.surface.clone())?;
        let face_id = raw.insert_face(Face {
            front: Some(front_shell),
            back: Some(back_shell),
            loops: Vec::new(),
            surface: Some(sid),
            sense: fdata.outward_sense,
        })?;

        for lp_edges in &fdata.loops {
            let lp_id = raw.insert_loop(Loop {
                face: face_id,
                fins: Vec::new(),
            })?;

            for e in lp_edges {
                if e.is_ring {
                    let q0 = eval_curve_pt_d1(&e.curve, 0.0).0;
                    let q1 = eval_curve_pt_d1(&e.curve, 2.094_395_1).0;
                    let q2 = eval_curve_pt_d1(&e.curve, 4.188_790_2).0;

                    // Compute desired 3D loop tangent of `e` at a point!
                    let mut matched_idx = None;
                    for (r_idx, re) in ring_edges.iter().enumerate() {
                        let tol = (re.tol.max(e.tol) + p.default_local()) * 2.5;
                        let mut ok = true;
                        for &sq in &re.sample_pts {
                            if let Ok((_, d)) = project_to_curve_direct(&e.curve, sq, p) {
                                if d > tol {
                                    ok = false;
                                    break;
                                }
                            } else {
                                ok = false;
                                break;
                            }
                        }
                        if ok {
                            matched_idx = Some(r_idx);
                            break;
                        }
                    }

                    let (edge_id, shared_curve, fin_sense) = if let Some(r_idx) = matched_idx {
                        let re = &mut ring_edges[r_idx];
                        if re.uses >= 2 {
                            return Err(Error::unimplemented(
                                "nonmanifold periodic ring edge in curved solid",
                            ));
                        }
                        re.uses += 1;
                        if e.tol > re.tol {
                            re.tol = e.tol;
                            if re.tol > p.default_local() {
                                raw.edge_mut(re.edge_id)?.tolerance =
                                    Some(Tolerance::new(re.tol, p)?);
                            }
                        }
                        let (ref_pt, ref_tan) = eval_curve_pt_d1(&re.curve, 0.0);
                        let (t_on_e, _) = project_to_curve_direct(&e.curve, ref_pt, p)?;
                        let (_, raw_e_tan) = eval_curve_pt_d1(&e.curve, t_on_e);
                        let loop_tan = if e.forward { raw_e_tan } else { -raw_e_tan };
                        let sense = if loop_tan.dot(ref_tan) >= 0.0 {
                            Sense::Positive
                        } else {
                            Sense::Negative
                        };
                        (re.edge_id, re.curve.clone(), sense)
                    } else {
                        let cid = raw.geom_mut().add_curve(e.curve.clone())?;
                        let local_tol = if e.tol > p.default_local() {
                            Some(Tolerance::new(e.tol, p)?)
                        } else {
                            None
                        };
                        let eid = raw.insert_edge(Edge {
                            fins: Vec::new(),
                            start: None,
                            end: None,
                            curve: Some(cid),
                            tolerance: local_tol,
                        })?;
                        let sense = if e.forward {
                            Sense::Positive
                        } else {
                            Sense::Negative
                        };
                        ring_edges.push(SharedRingEdge {
                            edge_id: eid,
                            curve: e.curve.clone(),
                            sample_pts: [q0, q1, q2],
                            tol: e.tol,
                            uses: 1,
                        });
                        (eid, e.curve.clone(), sense)
                    };

                    let seed_u = Some(e.start_uv().x);
                    let empty_store = GeomStore::default();
                    let pcurve_pos = build_pcurve_for_span(
                        &empty_store,
                        None,
                        &fdata.surface,
                        &shared_curve,
                        ParamRange::FULL_TURN,
                        seed_u,
                        p,
                    )?;
                    let fin_id = raw.insert_fin(Fin {
                        owner: lp_id,
                        edge: edge_id,
                        sense: fin_sense,
                    })?;
                    raw.edge_mut(edge_id)?.fins.push(fin_id);
                    raw.loop_mut(lp_id)?.fins.push(fin_id);
                    raw.set_fin_geometry(
                        fin_id,
                        FinGeometry {
                            pcurve: pcurve_pos,
                            edge_range: ParamRange::FULL_TURN,
                        },
                    )?;
                } else {
                    // Bounded edge! Note `e.range` runs `lo -> hi` in `e.curve`'s `+t` direction!
                    let p_lo = eval_curve_pt_d1(&e.curve, e.range.lo).0;
                    let p_hi = eval_curve_pt_d1(&e.curve, e.range.hi).0;
                    let mut get_vertex = |pt: Point3, tol: f64| -> Result<usize> {
                        for (idx, (v_pt, v_tol, vid)) in vertices_3d.iter_mut().enumerate() {
                            let merge_tol = ((*v_tol).max(tol) + p.default_local()) * 1.5;
                            if v_pt.distance(pt) <= merge_tol {
                                if tol > *v_tol {
                                    *v_tol = tol;
                                    if tol > p.default_local() {
                                        raw.vertex_mut(*vid)?.tolerance =
                                            Some(Tolerance::new(tol, p)?);
                                    }
                                }
                                return Ok(idx);
                            }
                        }
                        let local_tol = if tol > p.default_local() {
                            Some(Tolerance::new(tol, p)?)
                        } else {
                            None
                        };
                        let vid = raw.insert_vertex(Vertex {
                            point: pt,
                            tolerance: local_tol,
                        })?;
                        vertices_3d.push((pt, tol, vid));
                        Ok(vertices_3d.len() - 1)
                    };
                    let v_lo_idx = get_vertex(p_lo, e.tol)?;
                    let v_hi_idx = get_vertex(p_hi, e.tol)?;
                    if v_lo_idx == v_hi_idx {
                        return Err(Error::degenerate(
                            "collapsed bounded edge in curved Boolean assembly",
                        ));
                    }
                    let loop_start_idx = if e.forward { v_lo_idx } else { v_hi_idx };
                    let loop_end_idx = if e.forward { v_hi_idx } else { v_lo_idx };
                    let mid = e.mid_3d();

                    let mut matched_idx = None;
                    for (b_idx, be) in bounded_edges.iter().enumerate() {
                        let endpoints_match = (be.v_start == loop_start_idx
                            && be.v_end == loop_end_idx)
                            || (be.v_start == loop_end_idx && be.v_end == loop_start_idx);
                        let tol = (be.tol.max(e.tol) + p.default_local()) * 3.0;
                        if endpoints_match && be.mid_3d.distance(mid) <= tol {
                            matched_idx = Some(b_idx);
                            break;
                        }
                    }

                    let (edge_id, shared_curve, shared_range, fin_sense) =
                        if let Some(b_idx) = matched_idx {
                            let be = &mut bounded_edges[b_idx];
                            if be.uses >= 2 {
                                return Err(Error::unimplemented(
                                    "nonmanifold bounded edge in curved solid",
                                ));
                            }
                            be.uses += 1;
                            if e.tol > be.tol {
                                be.tol = e.tol;
                                if be.tol > p.default_local() {
                                    let t_obj = Tolerance::new(be.tol, p)?;
                                    raw.edge_mut(be.edge_id)?.tolerance = Some(t_obj);
                                    for &v_i in &[be.v_start, be.v_end] {
                                        let vid = vertices_3d[v_i].2;
                                        let cur_vt = raw.vertex_mut(vid)?.tolerance;
                                        raw.vertex_mut(vid)?.tolerance =
                                            Some(cur_vt.map_or(t_obj, |old| old.max(t_obj)));
                                    }
                                }
                            }
                            let sense = if loop_start_idx == be.v_start {
                                Sense::Positive
                            } else {
                                Sense::Negative
                            };
                            (be.edge_id, be.curve.clone(), be.range, sense)
                        } else {
                            // Build canonical `Curve::Line` through welded vertex coordinates so straight
                            // edges hit vertices to 0 ulp!
                            let (canon_curve, canon_range) = match &e.curve {
                                Curve::Line(_) => {
                                    let pa = vertices_3d[v_lo_idx].0;
                                    let pb = vertices_3d[v_hi_idx].0;
                                    let l = Line::through(pa, pb, p)?;
                                    let r = ParamRange::bounded(0.0, l.closest_param(pb));
                                    (Curve::Line(l), r)
                                }
                                Curve::Circle(_) | Curve::Ellipse(_) => {
                                    let pa = vertices_3d[v_lo_idx].0;
                                    let pb = vertices_3d[v_hi_idx].0;
                                    let t0 =
                                        project_to_curve_direct(&e.curve, pa, p)?.0.rem_euclid(TAU);
                                    let mut t1 =
                                        project_to_curve_direct(&e.curve, pb, p)?.0.rem_euclid(TAU);
                                    if t1 <= t0 {
                                        t1 += TAU;
                                    }
                                    (e.curve.clone(), ParamRange::bounded(t0, t1))
                                }
                                Curve::BCurve(_) => (e.curve.clone(), e.range),
                                _ => {
                                    return Err(Error::unimplemented(
                                        "procedural curve in curved Boolean assembly",
                                    ));
                                }
                            };
                            let cid = raw.geom_mut().add_curve(canon_curve.clone())?;
                            let local_tol = if e.tol > p.default_local() {
                                let t_obj = Tolerance::new(e.tol, p)?;
                                for &v_i in &[v_lo_idx, v_hi_idx] {
                                    let vid = vertices_3d[v_i].2;
                                    let cur_vt = raw.vertex_mut(vid)?.tolerance;
                                    raw.vertex_mut(vid)?.tolerance =
                                        Some(cur_vt.map_or(t_obj, |old| old.max(t_obj)));
                                }
                                Some(t_obj)
                            } else {
                                None
                            };
                            let eid = raw.insert_edge(Edge {
                                fins: Vec::new(),
                                start: Some(vertices_3d[v_lo_idx].2),
                                end: Some(vertices_3d[v_hi_idx].2),
                                curve: Some(cid),
                                tolerance: local_tol,
                            })?;
                            let sense = if e.forward {
                                Sense::Positive
                            } else {
                                Sense::Negative
                            };
                            bounded_edges.push(SharedBoundedEdge {
                                edge_id: eid,
                                v_start: v_lo_idx,
                                v_end: v_hi_idx,
                                mid_3d: mid,
                                curve: canon_curve.clone(),
                                range: canon_range,
                                tol: e.tol,
                                uses: 1,
                            });
                            (eid, canon_curve, canon_range, sense)
                        };

                    // Synchronize `FinGeometry.pcurve` with `shared_curve` over `shared_range`!
                    let seed_u = Some(if fin_sense == Sense::Positive {
                        e.start_uv().x
                    } else {
                        e.end_uv().x
                    });
                    let empty_store = GeomStore::default();
                    let pcurve_pos = build_pcurve_for_span(
                        &empty_store,
                        None,
                        &fdata.surface,
                        &shared_curve,
                        shared_range,
                        seed_u,
                        p,
                    )?;
                    let fin_id = raw.insert_fin(Fin {
                        owner: lp_id,
                        edge: edge_id,
                        sense: fin_sense,
                    })?;
                    raw.edge_mut(edge_id)?.fins.push(fin_id);
                    raw.loop_mut(lp_id)?.fins.push(fin_id);
                    raw.set_fin_geometry(
                        fin_id,
                        FinGeometry {
                            pcurve: pcurve_pos,
                            edge_range: shared_range,
                        },
                    )?;
                }
            }
            raw.face_mut(face_id)?.loops.push(lp_id);
        }

        raw.shell_mut(front_shell)?.faces.push(face_id);
        raw.shell_mut(back_shell)?.faces.push(face_id);
    }

    if bounded_edges.iter().any(|be| be.uses != 2) || ring_edges.iter().any(|re| re.uses != 2) {
        return Err(Error::unimplemented(
            "curved Boolean shell has unmatched or nonmanifold edges",
        ));
    }
    Ok(())
}

fn assemble_curved_solids(m: &mut Model, kept_faces: &[ExtractedFace]) -> Result<Vec<BodyId>> {
    if kept_faces.is_empty() {
        return Ok(Vec::new());
    }
    let p = *m.precision();
    let n = kept_faces.len();
    let mut adj = vec![Vec::new(); n];
    for i in 0..n {
        for j in (i + 1)..n {
            let mut shares_edge = false;
            'edge_search: for lpa in &kept_faces[i].loops {
                for ea in lpa {
                    for lpb in &kept_faces[j].loops {
                        for eb in lpb {
                            if edges_match_3d(ea, eb, &p) {
                                shares_edge = true;
                                break 'edge_search;
                            }
                        }
                    }
                }
            }
            if shares_edge {
                adj[i].push(j);
                adj[j].push(i);
            }
        }
    }

    let mut seen = BTreeSet::new();
    let mut shell_groups: Vec<Vec<ExtractedFace>> = Vec::new();
    for root in 0..n {
        if !seen.insert(root) {
            continue;
        }
        let mut stack = vec![root];
        let mut comp = Vec::new();
        while let Some(cur) = stack.pop() {
            comp.push(kept_faces[cur].clone());
            for &nxt in &adj[cur] {
                if seen.insert(nxt) {
                    stack.push(nxt);
                }
            }
        }
        shell_groups.push(comp);
    }

    let mut outer_shells: Vec<Vec<ExtractedFace>> = Vec::new();
    let mut cavity_shells: Vec<Vec<ExtractedFace>> = Vec::new();
    for grp in shell_groups {
        if is_shell_outward(m.geom(), &grp, &p)? {
            outer_shells.push(grp);
        } else {
            cavity_shells.push(grp);
        }
    }

    if outer_shells.is_empty() {
        return Err(Error::unimplemented(
            "curved Boolean produced cavity shells without an enclosing outer shell",
        ));
    }

    let mut cavities_per_outer: Vec<Vec<Vec<ExtractedFace>>> = vec![Vec::new(); outer_shells.len()];
    for cav in cavity_shells {
        let (cav_pt, _) = sample_face_interior_3d(m.geom(), &cav[0], &p)?;
        let mut owner = None;
        for (oi, outer) in outer_shells.iter().enumerate() {
            if point_in_solid(m.geom(), outer, cav_pt, &p)?.0 == Sign::Positive {
                owner = Some(oi);
                break;
            }
        }
        let oi = owner.ok_or_else(|| {
            Error::unimplemented("cavity shell is not enclosed by any outer solid component")
        })?;
        cavities_per_outer[oi].push(cav);
    }

    let mut bodies = Vec::with_capacity(outer_shells.len());
    for (outer, cavs) in outer_shells.into_iter().zip(cavities_per_outer) {
        let (body, void_sh, mat_reg, mat_sh) = {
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
            (b, void_sh, mat_reg, mat_sh)
        };

        populate_shell_faces_into_body(m, void_sh, mat_sh, &outer, &p)?;

        for cav in &cavs {
            let (cav_front, cav_back) = {
                let mut raw = m.raw();
                let cav_reg = raw.insert_region(Region {
                    body,
                    solid: false,
                    shells: Vec::new(),
                })?;
                let cav_front = raw.insert_shell(Shell {
                    region: cav_reg,
                    faces: Vec::new(),
                    wire_edges: Vec::new(),
                    acorn_vertices: Vec::new(),
                })?;
                let cav_back = raw.insert_shell(Shell {
                    region: mat_reg,
                    faces: Vec::new(),
                    wire_edges: Vec::new(),
                    acorn_vertices: Vec::new(),
                })?;
                raw.region_mut(cav_reg)?.shells.push(cav_front);
                raw.region_mut(mat_reg)?.shells.push(cav_back);
                raw.body_mut(body)?.regions.push(cav_reg);
                (cav_front, cav_back)
            };
            populate_shell_faces_into_body(m, cav_front, cav_back, cav, &p)?;
        }
        body_check_complete(m, body)?;
        bodies.push(body);
    }
    Ok(bodies)
}

pub(crate) fn body_boolean_curved(
    model: &mut Model,
    first: BodyId,
    second: BodyId,
    operation: BooleanOperation,
) -> Result<Vec<BodyId>> {
    body_check_complete(model, first)?;
    body_check_complete(model, second)?;
    if model.body(first)?.kind != BodyKind::Solid || model.body(second)?.kind != BodyKind::Solid {
        return Err(Error::invalid_argument("operation requires a solid"));
    }

    let p = *model.precision();
    let faces_a = extract_solid_faces(model, first)?;
    let faces_b = extract_solid_faces(model, second)?;
    let bound_radius = body_extent_radius(&faces_a).max(body_extent_radius(&faces_b));

    let mut cuts_a: Vec<Vec<FaceCut>> = vec![Vec::new(); faces_a.len()];
    let mut cuts_b: Vec<Vec<FaceCut>> = vec![Vec::new(); faces_b.len()];

    for ia in 0..faces_a.len() {
        for ib in 0..faces_b.len() {
            let ssi = intersect_face_carriers(&faces_a[ia], &faces_b[ib], &p)?;
            match ssi {
                CertifiedSsiResult::Empty | CertifiedSsiResult::Points(_) => {}
                CertifiedSsiResult::Overlap => {
                    inject_overlap_cuts(
                        model.geom(),
                        &faces_a,
                        ia,
                        &faces_b,
                        ib,
                        bound_radius,
                        &mut cuts_a[ia],
                        &mut cuts_b[ib],
                        &p,
                    )?;
                }
                CertifiedSsiResult::Branches(branches) => {
                    for br in &branches {
                        clip_branch_to_face_pair(
                            model.geom(),
                            &faces_a,
                            ia,
                            &faces_b,
                            ib,
                            br,
                            bound_radius,
                            &mut cuts_a[ia],
                            &mut cuts_b[ib],
                            &p,
                        )?;
                    }
                }
            }
        }
    }

    let mut sub_a = Vec::new();
    for (ia, fa) in faces_a.iter().enumerate() {
        let dedup = deduplicate_face_cuts(std::mem::take(&mut cuts_a[ia]), &p);
        let chained = chain_interior_closed_cuts(model.geom(), fa, dedup, &p)?;
        sub_a.extend(subdivide_face(model.geom(), fa, &chained, &p)?);
    }

    let mut sub_b = Vec::new();
    for (ib, fb) in faces_b.iter().enumerate() {
        let dedup = deduplicate_face_cuts(std::mem::take(&mut cuts_b[ib]), &p);
        let chained = chain_interior_closed_cuts(model.geom(), fb, dedup, &p)?;
        sub_b.extend(subdivide_face(model.geom(), fb, &chained, &p)?);
    }

    let mut kept: Vec<ExtractedFace> = Vec::new();

    for sa in &sub_a {
        let (pt, n_a) = sample_face_interior_3d(model.geom(), sa, &p)?;
        let (cls, opt_nb) = point_in_solid(model.geom(), &faces_b, pt, &p)?;
        let take = match cls {
            Sign::Positive => matches!(operation, BooleanOperation::Intersection),
            Sign::Negative => matches!(
                operation,
                BooleanOperation::Union | BooleanOperation::Difference
            ),
            Sign::Zero => {
                let nb = opt_nb.unwrap_or(n_a);
                if n_a.dot(nb) >= 0.0 {
                    matches!(
                        operation,
                        BooleanOperation::Union | BooleanOperation::Intersection
                    )
                } else {
                    matches!(operation, BooleanOperation::Difference)
                }
            }
        };
        if take {
            kept.push(sa.clone());
        }
    }

    for sb in &sub_b {
        let (pt, _n_b) = sample_face_interior_3d(model.geom(), sb, &p)?;
        let (cls, _) = point_in_solid(model.geom(), &faces_a, pt, &p)?;
        match cls {
            Sign::Positive => match operation {
                BooleanOperation::Intersection => kept.push(sb.clone()),
                BooleanOperation::Difference => kept.push(reverse_face(sb)?),
                BooleanOperation::Union => {}
            },
            Sign::Negative => {
                if matches!(operation, BooleanOperation::Union) {
                    kept.push(sb.clone());
                }
            }
            Sign::Zero => {
                // Coplanar/co-surface duplicates are owned by `first` (`sub_a`).
            }
        }
    }

    model.transaction(|m| assemble_curved_solids(m, &kept))
}

/// General regularized solid Boolean dispatching across convex planar, non-convex planar,
/// analytic curved (`Cylinder`, `Cone`, `Sphere`, `Torus`), and tolerant freeform NURBS
/// (`BSurface`) B-rep solids. Every returned `BodyId` passes `body_check_complete`.
pub fn body_boolean_general(
    model: &mut Model,
    first: BodyId,
    second: BodyId,
    operation: BooleanOperation,
) -> Result<Vec<BodyId>> {
    crate::planar::body_boolean(model, first, second, operation)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::{
        body_ask_mass_properties, body_boolean, body_boolean_nonmanifold, body_create_solid_block,
        body_create_solid_cylinder, body_create_solid_sphere, body_hollow_planar,
        body_split_solid_by_sheet,
    };
    use gensolid_math::Frame;
    use proptest::prelude::*;

    fn sum_volumes(model: &Model, bodies: &[BodyId]) -> f64 {
        bodies
            .iter()
            .map(|&b| body_ask_mass_properties(model, b).unwrap().volume)
            .sum()
    }

    #[test]
    fn chained_nonconvex_planar_booleans_and_hollow_cavities_conserve_volume() {
        let p = Precision::DEFAULT;
        let mut m = Model::new(p);

        // `make_block` is centered at `frame.origin()`:
        // `base`: `[-2, 2] x [-2, 2] x [-1, 1]` (volume = 32)
        // `cutout`: centered at `(2, 2, 0)` with `(4, 4, 4)` -> `[0, 4] x [0, 4] x [-2, 2]`,
        // removing `[0, 2] x [0, 2] x [-1, 1]` (volume = 8 -> L-shape = 24)!
        let base = body_create_solid_block(&mut m, 4.0, 4.0, 2.0, &Frame::WORLD).unwrap();
        let cutout_frame =
            Frame::from_axis(Point3::new(2.0, 2.0, 0.0), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let cutout = body_create_solid_block(&mut m, 4.0, 4.0, 4.0, &cutout_frame).unwrap();
        let l_parts = body_boolean(&mut m, base, cutout, BooleanOperation::Difference).unwrap();
        assert_eq!(l_parts.len(), 1);
        let l_shape = l_parts[0];
        body_check_complete(&m, l_shape).unwrap();
        let v_l = body_ask_mass_properties(&m, l_shape).unwrap().volume;
        assert!((v_l - 24.0).abs() <= p.linear() * 500.0, "v_l = {v_l}");

        // Step 2: Chain another Boolean between the non-convex L-shape and a bridge block!
        let bridge_frame =
            Frame::from_axis(Point3::new(0.25, 0.25, 0.5), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let bridge = body_create_solid_block(&mut m, 2.5, 2.5, 2.0, &bridge_frame).unwrap();
        let v_b = body_ask_mass_properties(&m, bridge).unwrap().volume;

        let u_bodies = body_boolean(&mut m, l_shape, bridge, BooleanOperation::Union).unwrap();
        let i_bodies =
            body_boolean(&mut m, l_shape, bridge, BooleanOperation::Intersection).unwrap();
        let d_bodies = body_boolean(&mut m, l_shape, bridge, BooleanOperation::Difference).unwrap();
        for &b in u_bodies.iter().chain(&i_bodies).chain(&d_bodies) {
            body_check_complete(&m, b).unwrap();
        }
        let v_u = sum_volumes(&m, &u_bodies);
        let v_i = sum_volumes(&m, &i_bodies);
        let v_d = sum_volumes(&m, &d_bodies);
        assert!(
            (v_u + v_i - (v_l + v_b)).abs() <= p.linear() * 1000.0,
            "inclusion-exclusion failed: {v_u} + {v_i} != {v_l} + {v_b}"
        );
        assert!(
            (v_d + v_i - v_l).abs() <= p.linear() * 1000.0,
            "difference conservation failed: {v_d} + {v_i} != {v_l}"
        );

        // Step 3: Boolean on a cavitated `hollow_block` (`[-2, 2]^3`, sliced across `z > 0` by `[ -3, 3 ] x [ -3, 3 ] x [ 0, 4 ]`)!
        let outer = body_create_solid_block(&mut m, 4.0, 4.0, 4.0, &Frame::WORLD).unwrap();
        let hollow = body_hollow_planar(&mut m, outer, 0.5).unwrap();
        let v_hollow = body_ask_mass_properties(&m, hollow).unwrap().volume;
        let slicer_frame =
            Frame::from_axis(Point3::new(0.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let slicer = body_create_solid_block(&mut m, 6.0, 6.0, 4.0, &slicer_frame).unwrap();
        let half_cup = body_boolean(&mut m, hollow, slicer, BooleanOperation::Difference).unwrap();
        assert_eq!(half_cup.len(), 1);
        body_check_complete(&m, half_cup[0]).unwrap();
        let v_half = body_ask_mass_properties(&m, half_cup[0]).unwrap().volume;
        assert!(
            (v_half - v_hollow * 0.5).abs() <= p.linear() * 1000.0,
            "v_half = {v_half}, expected {}",
            v_hollow * 0.5
        );
    }

    #[test]
    fn nonmanifold_cellular_boolean_and_sheet_split_pass_complete_checks() {
        let p = Precision::DEFAULT;
        let mut m = Model::new(p);

        let a = body_create_solid_block(&mut m, 2.0, 2.0, 2.0, &Frame::WORLD).unwrap();
        let fb =
            Frame::from_axis(Point3::new(1.0, 0.5, 0.5), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let b = body_create_solid_block(&mut m, 2.0, 2.0, 2.0, &fb).unwrap();

        let cellular = body_boolean_nonmanifold(&mut m, a, b).unwrap();
        body_check_complete(&m, cellular).unwrap();
        assert_eq!(m.body(cellular).unwrap().kind, BodyKind::General);
        // 1 infinite void region + 3 solid regions (`A \ B`, `A ∩ B`, `B \ A`) = 4 regions!
        let regions = &m.body(cellular).unwrap().regions;
        assert_eq!(regions.len(), 4);
        assert!(!m.region(regions[0]).unwrap().solid);
        for &r in &regions[1..] {
            assert!(m.region(r).unwrap().solid);
        }
        // Verify internal two-sided partition faces and 3-fin non-manifold edges exist!
        let internal_faces = m
            .body_faces(cellular)
            .unwrap()
            .into_iter()
            .filter(|&fid| {
                let fc = m.face(fid).unwrap();
                let mf = fc
                    .front
                    .is_some_and(|s| m.region(m.shell(s).unwrap().region).unwrap().solid);
                let mb = fc
                    .back
                    .is_some_and(|s| m.region(m.shell(s).unwrap().region).unwrap().solid);
                mf && mb
            })
            .count();
        assert!(
            internal_faces >= 1,
            "expected shared internal partition faces"
        );
        let three_fin_edges = m
            .body_edges(cellular)
            .unwrap()
            .into_iter()
            .filter(|&eid| m.edge(eid).unwrap().fins.len() >= 3)
            .count();
        assert!(three_fin_edges >= 1, "expected 3-fin nonmanifold edges");

        // Now test `body_split_solid_by_sheet` with a valid full-coverage planar sheet at `z = 0.0`,
        // and verify a too-small sheet is rejected!
        let helper_box_frame =
            Frame::from_axis(Point3::new(0.0, 0.0, 0.5), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let helper_box = body_create_solid_block(&mut m, 4.0, 4.0, 1.0, &helper_box_frame).unwrap();
        let extracted = crate::body_extract_sheets(&mut m, helper_box).unwrap();
        let z0_sheet = extracted
            .into_iter()
            .find(|&sh| {
                m.body_vertices(sh)
                    .unwrap()
                    .iter()
                    .all(|&v| m.vertex(v).unwrap().point.z.abs() <= p.linear() * 10.0)
            })
            .unwrap();

        let split_body = body_split_solid_by_sheet(&mut m, a, z0_sheet).unwrap();
        body_check_complete(&m, split_body).unwrap();
        assert_eq!(m.body(split_body).unwrap().kind, BodyKind::General);
        assert_eq!(m.body(split_body).unwrap().regions.len(), 3);

        // Too-small sheet (`[-0.3, 0.3]^2` at `z = 0.0`) must be rejected!
        let tiny_frame =
            Frame::from_axis(Point3::new(0.0, 0.0, 0.25), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let tiny_box = body_create_solid_block(&mut m, 0.6, 0.6, 0.5, &tiny_frame).unwrap();
        let tiny_sheet = crate::body_extract_sheets(&mut m, tiny_box)
            .unwrap()
            .into_iter()
            .find(|&sh| {
                m.body_vertices(sh)
                    .unwrap()
                    .iter()
                    .all(|&v| m.vertex(v).unwrap().point.z.abs() <= p.linear() * 10.0)
            })
            .unwrap();
        assert!(body_split_solid_by_sheet(&mut m, a, tiny_sheet).is_err());
    }

    #[test]
    fn curved_booleans_handle_holes_bosses_tilted_ellipses_cavities_and_notches() {
        let p = Precision::DEFAULT;
        let mut m = Model::new(p);

        // 1. Over-extended cylinder through-hole in block `[-2, 2] x [-2, 2] x [0, 2]`:
        let bf =
            Frame::from_axis(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let block = body_create_solid_block(&mut m, 4.0, 4.0, 2.0, &bf).unwrap();
        let cf =
            Frame::from_axis(Point3::new(0.0, 0.0, -0.5), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let cyl = body_create_solid_cylinder(&mut m, 0.6, 3.0, &cf).unwrap();

        let drilled = body_boolean(&mut m, block, cyl, BooleanOperation::Difference).unwrap();
        assert_eq!(drilled.len(), 1);
        body_check_complete(&m, drilled[0]).unwrap();
        let v_drilled = body_ask_mass_properties(&m, drilled[0]).unwrap().volume;
        let expected = 32.0 - PI * 0.6 * 0.6 * 2.0;
        assert!(
            (v_drilled - expected).abs() <= p.linear() * 5000.0,
            "v_drilled = {v_drilled}, expected {expected}"
        );

        // 2. Flush boss `Union` (`Cylinder` sitting directly on `z = 2.0` plane of `block`!):
        let boss_f =
            Frame::from_axis(Point3::new(0.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let boss_cyl = body_create_solid_cylinder(&mut m, 0.75, 1.5, &boss_f).unwrap();
        let bossed = body_boolean(&mut m, block, boss_cyl, BooleanOperation::Union).unwrap();
        assert_eq!(bossed.len(), 1);
        body_check_complete(&m, bossed[0]).unwrap();
        let v_bossed = body_ask_mass_properties(&m, bossed[0]).unwrap().volume;
        let expected_boss = 32.0 + PI * 0.75 * 0.75 * 1.5;
        assert!(
            (v_bossed - expected_boss).abs() <= p.linear() * 5000.0,
            "v_bossed = {v_bossed}, expected {expected_boss}"
        );

        // 3. Tilted cylinder drilling an exact `Ellipse` hole through `block`!
        let tilt_f =
            Frame::from_axis(Point3::new(0.0, 0.0, -1.0), Vec3::new(0.25, 0.0, 1.0), &p).unwrap();
        let tilt_cyl = body_create_solid_cylinder(&mut m, 0.5, 4.0, &tilt_f).unwrap();
        let tilt_drilled =
            body_boolean(&mut m, block, tilt_cyl, BooleanOperation::Difference).unwrap();
        assert_eq!(tilt_drilled.len(), 1);
        body_check_complete(&m, tilt_drilled[0]).unwrap();
        // Oblique cylinder slice between parallel planes `z = 0` and `z = 2`:
        // Cross-section perpendicular to Z is an ellipse with area `(π r^2) / cos(θ)`,
        // so by Cavalieri's principle `V_removed = (π r^2 / cos θ) * H`!
        let cos_theta = tilt_f.z().z;
        let expected_tilt = 32.0 - (PI * 0.5 * 0.5 / cos_theta) * 2.0;
        let v_tilt = body_ask_mass_properties(&m, tilt_drilled[0])
            .unwrap()
            .volume;
        assert!(
            (v_tilt - expected_tilt).abs() <= 0.002,
            "v_tilt = {v_tilt}, expected {expected_tilt}"
        );

        // 4. Enclosed spherical cavity inside `block` (`Block \ Sphere`)!
        let sph_f =
            Frame::from_axis(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let sph = body_create_solid_sphere(&mut m, 0.6, &sph_f).unwrap();
        let cavitated = body_boolean(&mut m, block, sph, BooleanOperation::Difference).unwrap();
        assert_eq!(cavitated.len(), 1);
        body_check_complete(&m, cavitated[0]).unwrap();
        let v_cav = body_ask_mass_properties(&m, cavitated[0]).unwrap().volume;
        let expected_cav = 32.0 - (4.0 / 3.0) * PI * 0.6_f64.powi(3);
        assert!(
            (v_cav - expected_cav).abs() <= p.linear() * 5000.0,
            "v_cav = {v_cav}, expected {expected_cav}"
        );

        // 5. Side semicircular notch (`Cylinder` centered on `+X` wall `(2.0, 0.0)` of `block` — open-chord Tier 3!):
        let side_f =
            Frame::from_axis(Point3::new(2.0, 0.0, -0.5), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let side_cyl = body_create_solid_cylinder(&mut m, 0.8, 3.0, &side_f).unwrap();
        let notched = body_boolean(&mut m, block, side_cyl, BooleanOperation::Difference).unwrap();
        assert_eq!(notched.len(), 1);
        body_check_complete(&m, notched[0]).unwrap();
        let v_notched = body_ask_mass_properties(&m, notched[0]).unwrap().volume;
        let expected_notched = 32.0 - 0.5 * PI * 0.8 * 0.8 * 2.0;
        assert!(
            (v_notched - expected_notched).abs() <= 0.002,
            "v_notched = {v_notched}, expected {expected_notched}"
        );
    }

    #[test]
    fn tolerant_nurbs_perpendicular_cylinders_and_off_axis_sphere_drill_pass_checks() {
        let p = Precision::DEFAULT;
        let mut m = Model::new(p);

        // Perpendicular cylinders: main shaft `R = 1.4` along Z (`z in [-2, 2]`),
        // cross-cylinder `r = 0.55` along X (`x in [-2.5, 2.5]`, offset `y = 0.2`)!
        let f_main =
            Frame::from_axis(Point3::new(0.0, 0.0, -2.0), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let cyl_main = body_create_solid_cylinder(&mut m, 1.4, 4.0, &f_main).unwrap();
        let f_cross =
            Frame::from_axis(Point3::new(-2.5, 0.2, 0.0), Vec3::new(1.0, 0.0, 0.0), &p).unwrap();
        let cyl_cross = body_create_solid_cylinder(&mut m, 0.55, 5.0, &f_cross).unwrap();

        let v_a = body_ask_mass_properties(&m, cyl_main).unwrap().volume;
        let v_b = body_ask_mass_properties(&m, cyl_cross).unwrap().volume;

        let diff = body_boolean(&mut m, cyl_main, cyl_cross, BooleanOperation::Difference).unwrap();
        let uni = body_boolean(&mut m, cyl_main, cyl_cross, BooleanOperation::Union).unwrap();
        let inter =
            body_boolean(&mut m, cyl_main, cyl_cross, BooleanOperation::Intersection).unwrap();

        assert_eq!(diff.len(), 1);
        assert_eq!(uni.len(), 1);
        assert_eq!(inter.len(), 1);
        for &b in &[diff[0], uni[0], inter[0]] {
            body_check_complete(&m, b).unwrap();
        }

        let v_diff = body_ask_mass_properties(&m, diff[0]).unwrap().volume;
        let v_uni = body_ask_mass_properties(&m, uni[0]).unwrap().volume;
        let v_int = body_ask_mass_properties(&m, inter[0]).unwrap().volume;

        assert!(
            (v_uni + v_int - (v_a + v_b)).abs() <= 0.005,
            "cylinder-cylinder inclusion-exclusion failed: {v_uni} + {v_int} != {v_a} + {v_b}"
        );
        assert!(
            (v_diff + v_int - v_a).abs() <= 0.005,
            "cylinder-cylinder difference conservation failed: {v_diff} + {v_int} != {v_a}"
        );

        // Off-axis drilled sphere (`R = 1.5` drilled by `r = 0.45` cylinder offset at `x = 0.35`):
        let sph = body_create_solid_sphere(&mut m, 1.5, &Frame::WORLD).unwrap();
        let f_drill =
            Frame::from_axis(Point3::new(0.35, 0.0, -2.5), Vec3::new(0.0, 0.0, 1.0), &p).unwrap();
        let drill = body_create_solid_cylinder(&mut m, 0.45, 5.0, &f_drill).unwrap();
        let bead = body_boolean(&mut m, sph, drill, BooleanOperation::Difference).unwrap();
        assert_eq!(bead.len(), 1);
        body_check_complete(&m, bead[0]).unwrap();
        let bead_core = body_boolean(&mut m, sph, drill, BooleanOperation::Intersection).unwrap();
        assert_eq!(bead_core.len(), 1);
        body_check_complete(&m, bead_core[0]).unwrap();
        let v_sph = body_ask_mass_properties(&m, sph).unwrap().volume;
        let v_bead = body_ask_mass_properties(&m, bead[0]).unwrap().volume;
        let v_core = body_ask_mass_properties(&m, bead_core[0]).unwrap().volume;
        assert!(
            (v_bead + v_core - v_sph).abs() <= 0.005,
            "off-axis sphere drill conservation failed: {v_bead} + {v_core} != {v_sph}"
        );
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(10))]
        #[test]
        fn curved_drilled_blocks_in_random_frames_retain_exact_volume(
            bx in 2.5f64..4.5,
            by in 2.5f64..4.5,
            bz in 1.0f64..3.0,
            r in 0.25f64..0.75,
            ox in -4.0f64..4.0,
            oy in -4.0f64..4.0,
            oz in -4.0f64..4.0,
            ax in -0.6f64..0.6,
            ay in -0.6f64..0.6,
        ) {
            let p = Precision::DEFAULT;
            let mut m = Model::new(p);
            let frame = Frame::from_axis(Point3::new(ox, oy, oz), Vec3::new(ax, ay, 1.0), &p).unwrap();
            let block = body_create_solid_block(&mut m, bx, by, bz, &frame).unwrap();
            let cyl_origin = frame.origin() - frame.z() * (0.5 * bz + 0.5);
            let cyl_frame = Frame::new(cyl_origin, frame.z(), frame.x(), &p).unwrap();
            let cyl = body_create_solid_cylinder(&mut m, r, bz + 1.0, &cyl_frame).unwrap();

            let res = body_boolean(&mut m, block, cyl, BooleanOperation::Difference).unwrap();
            prop_assert_eq!(res.len(), 1);
            body_check_complete(&m, res[0]).unwrap();
            let vol = body_ask_mass_properties(&m, res[0]).unwrap().volume;
            let expected = bx * by * bz - PI * r * r * bz;
            prop_assert!((vol - expected).abs() <= 0.002, "vol={vol}, expected={expected}");
        }
    }
}
