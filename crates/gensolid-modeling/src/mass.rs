//! Exact planar and high-order divergence-theorem curved B-rep mass properties at unit density.
//! Planar straight-edged faces use exact simplex formulas (Mirtich, JGT 1(2), 1996);
//! curved-edge planar caps and curved surfaces (`Cylinder`, `Cone`, `Sphere`, `Torus`,
//! `BSurface`) use Green/Gauss-Legendre boundary & surface divergence integration with
//! zero mesh tessellation.

use std::f64::consts::{FRAC_PI_2, TAU};

use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{BCurve, Curve, ParamRange, Plane, Surface};
use gensolid_math::{Interval, Point2, Point3, Sign, Vec3};
use gensolid_topo::{BodyId, BodyKind, FaceId, FinId, Model, Sense};

/// Uniform-unit-density properties in source model units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MassProperties {
    /// Material volume (and mass at unit density).
    pub volume: f64,
    /// Area of the material boundary, including cavity boundaries.
    pub surface_area: f64,
    /// Centre of mass in the model coordinate frame.
    pub centroid: Point3,
    /// Symmetric inertia tensor about the centroid, expressed in world axes.
    pub inertia: [[f64; 3]; 3],
}

#[derive(Default)]
struct Sum {
    value: f64,
    correction: f64,
}
impl Sum {
    fn add(&mut self, x: f64) {
        let next = self.value + x;
        // This branch chooses a compensated arithmetic expression, not topology.
        self.correction += if self.value.abs() >= x.abs() {
            (self.value - next) + x
        } else {
            (x - next) + self.value
        };
        self.value = next;
    }
    fn total(&self) -> f64 {
        self.value + self.correction
    }
}

fn vector_interval(a: Vec3) -> [Interval; 3] {
    [
        Interval::point(a.x),
        Interval::point(a.y),
        Interval::point(a.z),
    ]
}
fn difference(a: Point3, b: Point3) -> [Interval; 3] {
    [
        Interval::point(a.x) - Interval::point(b.x),
        Interval::point(a.y) - Interval::point(b.y),
        Interval::point(a.z) - Interval::point(b.z),
    ]
}
fn determinant(a: [Interval; 3], b: [Interval; 3], c: [Interval; 3]) -> Interval {
    a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

/// 8-point Gauss-Legendre nodes and weights on `[-1, 1]`.
const GL8_NODES: [f64; 8] = [
    -0.960_289_856_497_536_3,
    -0.796_666_477_413_626_7,
    -0.525_532_409_916_329,
    -0.183_434_642_495_649_8,
    0.183_434_642_495_649_8,
    0.525_532_409_916_329,
    0.796_666_477_413_626_7,
    0.960_289_856_497_536_3,
];
const GL8_WEIGHTS: [f64; 8] = [
    0.101_228_536_290_376_26,
    0.222_381_034_453_374_48,
    0.313_706_645_877_887_27,
    0.362_683_783_378_361_96,
    0.362_683_783_378_361_96,
    0.313_706_645_877_887_27,
    0.222_381_034_453_374_48,
    0.101_228_536_290_376_26,
];

struct Accumulators {
    volume: Sum,
    area: Sum,
    moment: [Sum; 3],
    second: [[Sum; 3]; 3],
    volume_interval: Interval,
}

impl Default for Accumulators {
    fn default() -> Self {
        Self {
            volume: Sum::default(),
            area: Sum::default(),
            moment: std::array::from_fn(|_| Sum::default()),
            second: std::array::from_fn(|_| std::array::from_fn(|_| Sum::default())),
            volume_interval: Interval::point(0.0),
        }
    }
}

fn body_reference_point(model: &Model, body: BodyId) -> Result<Point3> {
    let vertices = model.body_vertices(body)?;
    if let Some(&first) = vertices.first() {
        return Ok(model.vertex(first)?.point);
    }
    for face_id in model.body_faces(body)? {
        if let Some(sid) = model.face(face_id)?.surface {
            let pt = match model.geom().surface(sid)? {
                Surface::Plane(s) => s.frame().origin(),
                Surface::Cylinder(s) => s.frame().origin(),
                Surface::Cone(s) => s.frame().origin(),
                Surface::Sphere(s) => s.frame().origin(),
                Surface::Torus(s) => s.frame().origin(),
                Surface::BSurface(bs) => {
                    let (u, v) = bs.ranges();
                    bs.eval(0.5 * (u.lo + u.hi), 0.5 * (v.lo + v.hi)).point
                }
                _ => Point3::ORIGIN,
            };
            return Ok(pt);
        }
    }
    Err(Error::degenerate("body has no geometry"))
}

fn edge_param_interval(model: &Model, fin_id: FinId, p: &Precision) -> Result<(ParamRange, bool)> {
    let fin = model.fin(fin_id)?;
    let edge = model.edge(fin.edge)?;
    let cid = edge
        .curve
        .ok_or_else(|| Error::invalid_argument("boundary edge has no curve"))?;
    let forward = fin.sense == Sense::Positive;
    if let Some(fg) = model.fin_geometry(fin_id)? {
        return Ok((fg.edge_range, forward));
    }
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
            Ok((ParamRange::bounded(t0, t1), forward))
        }
        (None, None) if range.is_bounded() => Ok((range, forward)),
        _ => Err(Error::unimplemented("unbounded edge in mass integration")),
    }
}

fn integrate_curved_edge_plane(
    model: &Model,
    face_id: FaceId,
    plane: &Plane,
    out: bool,
    sign: f64,
    reference: Point3,
    acc: &mut Accumulators,
) -> Result<()> {
    let p = model.precision();
    let normal = (plane.frame().z() * sign)
        .normalized(0.0)
        .ok_or_else(|| Error::degenerate("face normal is singular"))?;
    let anchor = plane.frame().origin();
    let a_vec = anchor - reference;
    let a_arr = [a_vec.x, a_vec.y, a_vec.z];

    let mut face_area = Sum::default();
    let mut face_volume = Sum::default();
    let face = model.face(face_id)?;

    for &loop_id in &face.loops {
        let mut fins = model.loop_(loop_id)?.fins.clone();
        if !out {
            fins.reverse();
        }
        for fin_id in fins {
            let fin = model.fin(fin_id)?;
            let edge = model.edge(fin.edge)?;
            let cid = edge
                .curve
                .ok_or_else(|| Error::invalid_argument("boundary edge has no curve"))?;
            let (er, edge_fwd) = edge_param_interval(model, fin_id, p)?;
            let traverse_fwd = edge_fwd == out;
            let curve = model.geom().curve(cid)?;
            let n_sub = match curve {
                Curve::Line(_) => 2usize,
                Curve::Circle(_) | Curve::Ellipse(_) => 8,
                Curve::BCurve(bc) => (bc.points().len() * 2).clamp(4, 32),
                _ => 16,
            };
            let span = er.hi - er.lo;
            let dir_sign = if traverse_fwd { 1.0 } else { -1.0 };

            for sub in 0..n_sub {
                let s0 = er.lo + span * (sub as f64 / n_sub as f64);
                let s1 = er.lo + span * ((sub + 1) as f64 / n_sub as f64);
                let half = 0.5 * (s1 - s0);
                let mid = 0.5 * (s0 + s1);
                for (&xi, &wi) in GL8_NODES.iter().zip(&GL8_WEIGHTS) {
                    let t = mid + half * xi;
                    let d = model.geom().eval_curve(cid, t)?;
                    let vel = d.d1 * (dir_sign * half * wi);
                    let da = 0.5 * (d.point - anchor).cross(vel).dot(normal);
                    face_area.add(da);

                    let b_vec = d.point - reference;
                    let b_arr = [b_vec.x, b_vec.y, b_vec.z];
                    let dv = a_vec.dot(b_vec.cross(vel)) / 6.0;
                    face_volume.add(dv);
                    acc.volume.add(dv);
                    for i in 0..3 {
                        acc.moment[i].add(dv * (a_arr[i] + 2.0 * b_arr[i]) / 4.0);
                        for j in 0..3 {
                            let term = 0.1 * a_arr[i] * a_arr[j]
                                + 0.1 * (a_arr[i] * b_arr[j] + a_arr[j] * b_arr[i])
                                + 0.3 * b_arr[i] * b_arr[j];
                            acc.second[i][j].add(dv * term);
                        }
                    }
                }
            }
        }
    }

    let fa = face_area.total();
    let fv = face_volume.total();
    let area_margin = p.linear() * p.linear();
    if !fa.is_finite()
        || (Interval::point(fa) - Interval::point(area_margin)).sign() != Some(Sign::Positive)
    {
        return Err(Error::degenerate(
            "positive oriented boundary area cannot be certified",
        ));
    }
    acc.area.add(fa);
    let vol_err = p.linear() * fa;
    acc.volume_interval = acc.volume_interval
        + Interval::new((fv - vol_err).next_down(), (fv + vol_err).next_up())
            .ok_or_else(|| Error::degenerate("nonfinite curved-cap volume enclosure"))?;
    Ok(())
}

fn eval_surface_point_and_normal(
    model: &Model,
    surface: &Surface,
    u: f64,
    v: f64,
) -> Result<(Point3, Vec3)> {
    let d = match surface {
        Surface::Plane(s) => s.eval(u, v),
        Surface::Cylinder(s) => s.eval(u, v),
        Surface::Cone(s) => s.eval(u, v),
        Surface::Sphere(s) => s.eval(u, v),
        Surface::Torus(s) => s.eval(u, v),
        Surface::BSurface(s) => s.eval(u, v),
        _ => {
            return Err(Error::unimplemented(
                "procedural surface mass integration requires explicit carrier",
            ));
        }
    };
    let _ = model;
    Ok((d.point, d.du.cross(d.dv)))
}

fn integrate_uv_rectangle(
    model: &Model,
    surface: &Surface,
    u_range: ParamRange,
    v_range: ParamRange,
    sign: f64,
    reference: Point3,
    acc: &mut Accumulators,
) -> Result<()> {
    let p = model.precision();
    let (nu, nv) = match surface {
        Surface::Sphere(_) | Surface::Torus(_) => (12usize, 8usize),
        Surface::Cylinder(_) | Surface::Cone(_) => (12, 2),
        Surface::BSurface(bs) => {
            let (cu, cv) = bs.counts();
            (cu.clamp(2, 12), cv.clamp(2, 12))
        }
        _ => (8, 8),
    };
    let mut face_area = Sum::default();
    let mut face_vol = Sum::default();

    let du_step = (u_range.hi - u_range.lo) / (nu as f64);
    let dv_step = (v_range.hi - v_range.lo) / (nv as f64);

    for iu in 0..nu {
        let u0 = u_range.lo + (iu as f64) * du_step;
        let um = u0 + 0.5 * du_step;
        let uh = 0.5 * du_step;
        for iv in 0..nv {
            let v0 = v_range.lo + (iv as f64) * dv_step;
            let vm = v0 + 0.5 * dv_step;
            let vh = 0.5 * dv_step;
            for (&xu, &wu) in GL8_NODES.iter().zip(&GL8_WEIGHTS) {
                let u = um + uh * xu;
                for (&xv, &wv) in GL8_NODES.iter().zip(&GL8_WEIGHTS) {
                    let v = vm + vh * xv;
                    let weight = uh * vh * wu * wv;
                    let (pt, raw_n) = eval_surface_point_and_normal(model, surface, u, v)?;
                    let n_out = raw_n * sign;
                    face_area.add(raw_n.length() * weight);

                    let rel = pt - reference;
                    let r_arr = [rel.x, rel.y, rel.z];
                    let k_val = rel.dot(n_out) * weight;
                    let dv = k_val / 3.0;
                    face_vol.add(dv);
                    acc.volume.add(dv);
                    for i in 0..3 {
                        acc.moment[i].add(0.25 * r_arr[i] * k_val);
                        for j in 0..3 {
                            acc.second[i][j].add(0.2 * r_arr[i] * r_arr[j] * k_val);
                        }
                    }
                }
            }
        }
    }

    let fa = face_area.total();
    let fv = face_vol.total();
    if !fa.is_finite()
        || (Interval::point(fa) - Interval::point(p.linear() * p.linear())).sign()
            != Some(Sign::Positive)
    {
        return Err(Error::degenerate(
            "positive oriented boundary area cannot be certified",
        ));
    }
    acc.area.add(fa);
    let vol_err = p.linear() * fa;
    acc.volume_interval = acc.volume_interval
        + Interval::new((fv - vol_err).next_down(), (fv + vol_err).next_up())
            .ok_or_else(|| Error::degenerate("nonfinite curved volume enclosure"))?;
    Ok(())
}

fn project_analytic_uv(surface: &Surface, pt: Point3, prev_u: Option<f64>) -> Result<Point2> {
    let unwrap = |mut u: f64| -> f64 {
        if let Some(pu) = prev_u {
            while u - pu > std::f64::consts::PI {
                u -= TAU;
            }
            while pu - u > std::f64::consts::PI {
                u += TAU;
            }
        }
        u
    };
    match surface {
        Surface::Cylinder(cyl) => {
            let l = cyl.frame().to_local(pt);
            Ok(Point2::new(unwrap(l.y.atan2(l.x)), l.z))
        }
        Surface::Cone(cone) => {
            let l = cone.frame().to_local(pt);
            Ok(Point2::new(unwrap(l.y.atan2(l.x)), l.z))
        }
        Surface::Sphere(sph) => {
            let l = sph.frame().to_local(pt) / sph.radius();
            let v = l.z.clamp(-1.0, 1.0).asin();
            Ok(Point2::new(unwrap(l.y.atan2(l.x)), v))
        }
        Surface::Torus(tor) => {
            let (major, _) = tor.radii();
            let l = tor.frame().to_local(pt);
            let u = unwrap(l.y.atan2(l.x));
            let rho = l.x.hypot(l.y) - major;
            let v = l.z.atan2(rho);
            Ok(Point2::new(u, v))
        }
        _ => Err(Error::unimplemented(
            "missing UV pcurve on freeform surface fin",
        )),
    }
}

fn uv_pcurve_for_fin(model: &Model, surface: &Surface, fin_id: FinId, out: bool) -> Result<BCurve> {
    let p = model.precision();
    let fin = model.fin(fin_id)?;
    let forward = (fin.sense == Sense::Positive) == out;
    if let Some(fg) = model.fin_geometry(fin_id)? {
        return if forward {
            Ok(fg.pcurve.clone())
        } else {
            fg.pcurve.reversed()
        };
    }
    let edge = model.edge(fin.edge)?;
    let cid = edge
        .curve
        .ok_or_else(|| Error::invalid_argument("boundary edge has no curve"))?;
    if let Surface::BSurface(bs) = surface {
        let curve = model.geom().curve(cid)?;
        if let (Some(a), Some(b)) = (edge.start, edge.end) {
            let mut c3 = match curve {
                Curve::BCurve(c) => c.clone(),
                Curve::Line(_) => {
                    crate::boundary::line(model.vertex(a)?.point, model.vertex(b)?.point)?
                }
                _ => {
                    return Err(Error::unimplemented(
                        "analytic edge on BSurface without FinGeometry",
                    ));
                }
            };
            if !forward {
                c3 = c3.reversed()?;
            }
            let canon = crate::patch::patch_face(bs)?;
            for ce in canon.edges {
                if crate::boundary::same_curve(&c3, &ce.curve, p)?
                    && let Some(uv) = ce.uv
                {
                    return Ok(uv);
                }
                if crate::boundary::same_curve(&c3, &ce.curve.reversed()?, p)?
                    && let Some(uv) = ce.uv
                {
                    return uv.reversed();
                }
            }
        }
        return Err(Error::unimplemented(
            "BSurface fin lacks explicit FinGeometry and is not an untrimmed boundary edge",
        ));
    }

    // Analytic curved surface without explicit `FinGeometry`: fit high-accuracy polyline/cubic UV curve!
    let (er, _) = edge_param_interval(model, fin_id, p)?;
    let n_pts = 32usize;
    let mut uv_pts = Vec::with_capacity(n_pts + 1);
    let mut prev_u = None;
    for k in 0..=n_pts {
        let frac = if forward {
            k as f64 / n_pts as f64
        } else {
            1.0 - (k as f64 / n_pts as f64)
        };
        let t = er.lo + (er.hi - er.lo) * frac;
        let pt = model.geom().eval_curve(cid, t)?.point;
        let uv = project_analytic_uv(surface, pt, prev_u)?;
        prev_u = Some(uv.x);
        uv_pts.push(Point3::new(uv.x, uv.y, 0.0));
    }
    let mut knots = Vec::with_capacity(n_pts + 3);
    knots.extend([0.0, 0.0]);
    for k in 1..n_pts {
        knots.push(k as f64 / n_pts as f64);
    }
    knots.extend([1.0, 1.0]);
    BCurve::new(1, knots, uv_pts, None)
}

fn integrate_curved_face(
    model: &Model,
    face_id: FaceId,
    surface: &Surface,
    out: bool,
    sign: f64,
    reference: Point3,
    acc: &mut Accumulators,
) -> Result<()> {
    let p = model.precision();
    let face = model.face(face_id)?;

    if face.loops.is_empty() {
        let (ur, vr) = match surface {
            Surface::Sphere(_) => (
                ParamRange::FULL_TURN,
                ParamRange::bounded(-FRAC_PI_2, FRAC_PI_2),
            ),
            Surface::Torus(_) => (ParamRange::FULL_TURN, ParamRange::FULL_TURN),
            Surface::BSurface(bs) => bs.ranges(),
            _ => {
                return Err(Error::unimplemented(
                    "loop-less curved face is only valid for closed surfaces",
                ));
            }
        };
        return integrate_uv_rectangle(model, surface, ur, vr, sign, reference, acc);
    }

    let mut uv_curves = Vec::new();
    let mut net_du = 0.0_f64;
    let mut v_min = f64::INFINITY;
    for &loop_id in &face.loops {
        let mut fins = model.loop_(loop_id)?.fins.clone();
        if !out {
            fins.reverse();
        }
        for fin_id in fins {
            let uvc = uv_pcurve_for_fin(model, surface, fin_id, out)?;
            let r = uvc.range();
            let p0 = uvc.eval(r.lo).point;
            let p1 = uvc.eval(r.hi).point;
            net_du += p1.x - p0.x;
            for pt in uvc.points() {
                v_min = v_min.min(pt.y);
            }
            uv_curves.push(uvc);
        }
    }

    let v_ref = match surface {
        Surface::Cone(cone) => {
            let (r0, alpha) = cone.shape();
            if r0 <= p.linear() {
                0.0
            } else if net_du.abs() > 1.0 {
                -r0 / alpha.tan()
            } else {
                v_min
            }
        }
        Surface::Sphere(_) if net_du.abs() > 1.0 => {
            if net_du * sign > 0.0 {
                FRAC_PI_2
            } else {
                -FRAC_PI_2
            }
        }
        _ => v_min,
    };

    let mut raw_uv_area = Sum::default();
    let mut face_vol = Sum::default();
    let mut face_mom: [Sum; 3] = std::array::from_fn(|_| Sum::default());
    let mut face_sec: [[Sum; 3]; 3] =
        std::array::from_fn(|_| std::array::from_fn(|_| Sum::default()));

    // Green's theorem: `\iint_D g(u, v) du dv = -\sum \int_{t0}^{t1} (\int_{v_ref}^{v(t)} g(u(t), \eta) d\eta) u'(t) dt`
    for uvc in &uv_curves {
        let spans = gensolid_geom::ParamRange::bounded(uvc.range().lo, uvc.range().hi);
        let n_sub = (uvc.points().len()).clamp(2, 16);
        let dt_step = (spans.hi - spans.lo) / (n_sub as f64);
        for isub in 0..n_sub {
            let t0 = spans.lo + (isub as f64) * dt_step;
            let tm = t0 + 0.5 * dt_step;
            let th = 0.5 * dt_step;
            for (&xt, &wt) in GL8_NODES.iter().zip(&GL8_WEIGHTS) {
                let t = tm + th * xt;
                let dc = uvc.eval(t);
                let du_dt = dc.d1.x;
                if du_dt.abs() <= p.solver() * p.solver() {
                    continue;
                }
                let u_val = dc.point.x;
                let v_top = dc.point.y;
                let dv_span = v_top - v_ref;
                if dv_span.abs() <= p.solver() * p.solver() {
                    continue;
                }
                let outer_w = -du_dt * th * wt;

                // Build V sub-intervals respecting `BSurface` V-knot breaks (e.g. `v = 0.5` on quarter-turn arcs)
                let (v_lo, v_hi, v_dir) = if v_top >= v_ref {
                    (v_ref, v_top, 1.0_f64)
                } else {
                    (v_top, v_ref, -1.0_f64)
                };
                let v_intervals: Vec<(f64, f64)> = match surface {
                    Surface::Cylinder(_) | Surface::Cone(_) => vec![(v_lo, v_hi)],
                    Surface::BSurface(bs) => {
                        let (_, pv) = bs.degrees();
                        let (_, nv) = bs.counts();
                        let (_, vk) = bs.knots();
                        let mut spans = Vec::new();
                        for i in pv..nv {
                            if vk[i] < vk[i + 1] {
                                let a = vk[i].max(v_lo);
                                let b = vk[i + 1].min(v_hi);
                                if b - a > p.solver() * p.solver() {
                                    spans.push((a, b));
                                }
                            }
                        }
                        if spans.is_empty() {
                            vec![(v_lo, v_hi)]
                        } else {
                            spans
                        }
                    }
                    _ => {
                        let step = (v_hi - v_lo) * 0.25;
                        (0..4)
                            .map(|iv| (v_lo + (iv as f64) * step, v_lo + ((iv + 1) as f64) * step))
                            .collect()
                    }
                };

                for (va, vb) in v_intervals {
                    let vm = 0.5 * (va + vb);
                    let vh_abs = 0.5 * (vb - va);
                    let vh = v_dir * vh_abs;
                    for (&xv, &wv) in GL8_NODES.iter().zip(&GL8_WEIGHTS) {
                        let eta = vm + vh_abs * xv;
                        // Oriented UV area element `d(u, v)` with face orientation multiplier `sign`:
                        let w2d = sign * outer_w * vh * wv;
                        let (pt, raw_n) =
                            eval_surface_point_and_normal(model, surface, u_val, eta)?;
                        raw_uv_area.add(w2d * raw_n.length());

                        let n_out = raw_n * sign;
                        let rel = pt - reference;
                        let r_arr = [rel.x, rel.y, rel.z];
                        let k_val = w2d * rel.dot(n_out);
                        face_vol.add(k_val / 3.0);
                        for i in 0..3 {
                            face_mom[i].add(0.25 * r_arr[i] * k_val);
                            for j in 0..3 {
                                face_sec[i][j].add(0.2 * r_arr[i] * r_arr[j] * k_val);
                            }
                        }
                    }
                }
            }
        }
    }

    let fa = raw_uv_area.total();
    let fv = face_vol.total();
    if !fa.is_finite()
        || (Interval::point(fa) - Interval::point(p.linear() * p.linear())).sign()
            != Some(Sign::Positive)
    {
        return Err(Error::degenerate(
            "positive oriented boundary area cannot be certified",
        ));
    }
    acc.area.add(fa);
    acc.volume.add(fv);
    for i in 0..3 {
        acc.moment[i].add(face_mom[i].total());
        for (acc_sec, src_sec) in acc.second[i].iter_mut().zip(face_sec[i].iter()) {
            acc_sec.add(src_sec.total());
        }
    }
    let vol_err = p.linear() * fa;
    acc.volume_interval = acc.volume_interval
        + Interval::new((fv - vol_err).next_down(), (fv + vol_err).next_up())
            .ok_or_else(|| Error::degenerate("nonfinite curved volume enclosure"))?;
    Ok(())
}

/// Integrate checked planar and curved B-rep solid boundaries, including oriented holes,
/// finite cavities, ring edges, and closed loop-less analytic surfaces.
pub fn body_ask_mass_properties(model: &Model, body: BodyId) -> Result<MassProperties> {
    crate::body_check_complete(model, body)?;
    if model.body(body)?.kind != BodyKind::Solid {
        return Err(Error::unsupported("mass properties require a solid body"));
    }
    let reference = body_reference_point(model, body)?;
    let mut acc = Accumulators::default();
    let mut face_count = 0usize;

    for face_id in model.body_faces(body)? {
        let face = model.face(face_id)?;
        let material = |shell: Option<gensolid_topo::ShellId>| -> Result<bool> {
            match shell {
                Some(shell) => Ok(model.region(model.shell(shell)?.region)?.solid),
                None => Ok(false),
            }
        };
        let out = material(face.back)?;
        if out == material(face.front)? {
            continue;
        }
        face_count += 1;
        let surface_id = face
            .surface
            .ok_or_else(|| Error::invalid_argument("face has no surface"))?;
        let surface = model.geom().surface(surface_id)?.clone();
        let sign = if (face.sense == Sense::Positive) == out {
            1.0
        } else {
            -1.0
        };

        if let Surface::Plane(plane) = &surface {
            // Check whether all edges on this planar face are bounded `Curve::Line` edges:
            let mut all_straight_bounded = !face.loops.is_empty();
            for &loop_id in &face.loops {
                for &fin_id in &model.loop_(loop_id)?.fins {
                    let edge = model.edge(model.fin(fin_id)?.edge)?;
                    let cid = edge
                        .curve
                        .ok_or_else(|| Error::invalid_argument("boundary edge has no curve"))?;
                    if edge.start.is_none()
                        || edge.end.is_none()
                        || !matches!(model.geom().curve(cid)?, Curve::Line(_))
                    {
                        all_straight_bounded = false;
                        break;
                    }
                }
            }

            if !all_straight_bounded {
                integrate_curved_edge_plane(model, face_id, plane, out, sign, reference, &mut acc)?;
                continue;
            }

            let normal = plane.frame().z() * sign;
            let normal = normal
                .normalized(0.0)
                .ok_or_else(|| Error::degenerate("face normal is singular"))?;
            let mut face_area = Sum::default();
            let mut face_area_interval = Interval::point(0.0);
            for loop_id in &face.loops {
                let mut points = Vec::new();
                for fin in &model.loop_(*loop_id)?.fins {
                    let (start, _) = model.fin_vertices(*fin)?;
                    let vertex = start.ok_or_else(|| {
                        Error::unimplemented("mass integration requires bounded edges")
                    })?;
                    points.push(model.vertex(vertex)?.point);
                }
                if points.len() < 3 {
                    return Err(Error::degenerate("mass integration needs polygon loops"));
                }
                if !out {
                    points.reverse();
                }
                let anchor = points[0];
                for pair in points[1..].windows(2) {
                    let a = anchor - reference;
                    let b = pair[0] - reference;
                    let c = pair[1] - reference;
                    let det = a.dot(b.cross(c));
                    let v = det / 6.0;
                    acc.volume.add(v);
                    let sixth: f64 = 1.0 / 6.0;
                    let sixth = Interval::new(sixth.next_down(), sixth.next_up())
                        .ok_or_else(|| Error::internal("invalid exact integration coefficient"))?;
                    acc.volume_interval = acc.volume_interval
                        + determinant(
                            difference(anchor, reference),
                            difference(pair[0], reference),
                            difference(pair[1], reference),
                        ) * sixth;
                    let vectors = [[a.x, a.y, a.z], [b.x, b.y, b.z], [c.x, c.y, c.z]];
                    let sums = [a.x + b.x + c.x, a.y + b.y + c.y, a.z + b.z + c.z];
                    for i in 0..3 {
                        acc.moment[i].add(v * sums[i] / 4.0);
                        for j in 0..3 {
                            let diagonal = vectors
                                .iter()
                                .map(|vector| vector[i] * vector[j])
                                .sum::<f64>();
                            acc.second[i][j].add(v * (sums[i] * sums[j] + diagonal) / 20.0);
                        }
                    }
                    face_area.add((pair[0] - anchor).cross(pair[1] - anchor).dot(normal) / 2.0);
                    face_area_interval = face_area_interval
                        + determinant(
                            difference(pair[0], anchor),
                            difference(pair[1], anchor),
                            vector_interval(normal),
                        ) * Interval::point(0.5);
                }
            }
            if !face_area.total().is_finite() || face_area_interval.sign() != Some(Sign::Positive) {
                return Err(Error::degenerate(
                    "positive oriented boundary area cannot be certified",
                ));
            }
            acc.area.add(face_area.total());
        } else {
            integrate_curved_face(model, face_id, &surface, out, sign, reference, &mut acc)?;
        }
    }

    if face_count == 0 || acc.volume_interval.sign() != Some(Sign::Positive) {
        return Err(Error::degenerate(
            "positive material volume cannot be certified",
        ));
    }
    let volume = acc.volume.total();
    let offset = [
        acc.moment[0].total() / volume,
        acc.moment[1].total() / volume,
        acc.moment[2].total() / volume,
    ];
    let centroid = reference + Vec3::new(offset[0], offset[1], offset[2]);
    let centred: [[f64; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| acc.second[i][j].total() - volume * offset[i] * offset[j])
    });
    let inertia = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i == j {
                centred[(i + 1) % 3][(i + 1) % 3] + centred[(i + 2) % 3][(i + 2) % 3]
            } else {
                -centred[i][j]
            }
        })
    });
    let result = MassProperties {
        volume,
        surface_area: acc.area.total(),
        centroid,
        inertia,
    };
    if !result.volume.is_finite()
        || !result.surface_area.is_finite()
        || !result.centroid.is_finite()
        || result.inertia.iter().flatten().any(|x| !x.is_finite())
    {
        return Err(Error::degenerate("mass properties are not finite"));
    }
    Ok(result)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use gensolid_core::Precision;
    use gensolid_math::Frame;
    use proptest::prelude::*;
    use std::f64::consts::PI;

    proptest! {
        #[test]
        fn blocks_retain_closed_form_mass_after_random_rigid_motion(
            x in 0.01f64..20.0,y in 0.01f64..20.0,z in 0.01f64..20.0,
            ox in -30.0f64..30.0,oy in -30.0f64..30.0,oz in -30.0f64..30.0,
            ax in -1.0f64..1.0,ay in -1.0f64..1.0,az in 0.1f64..1.0,
        ) {
            let p=Precision::DEFAULT;
            let f=Frame::from_axis(Point3::new(ox,oy,oz),Vec3::new(ax,ay,az),&p).unwrap();
            let mut model=Model::new(p);
            let body=crate::body_create_solid_block(&mut model,x,y,z,&f).unwrap();
            let mass=body_ask_mass_properties(&model,body).unwrap();
            let expected=x*y*z;
            let area=2.0*(x*y+x*z+y*z);
            prop_assert!((mass.volume-expected).abs()<=p.linear()*area);
            prop_assert!((mass.surface_area-area).abs()<=p.linear()*(x+y+z)*model.body_edges(body).unwrap().len() as f64);
            prop_assert!((mass.centroid-f.origin()).length()<=p.linear());
            let axes=[f.x(),f.y(),f.z()];
            let principal=[expected*(y*y+z*z)/12.0,expected*(x*x+z*z)/12.0,expected*(x*x+y*y)/12.0];
            for i in 0..3 {for j in 0..3 {
                let component=|v:Vec3,index:usize|match index {0=>v.x,1=>v.y,_=>v.z};
                let expected=axes.iter().zip(principal).map(|(axis,moment)|component(*axis,i)*component(*axis,j)*moment).sum::<f64>();
                prop_assert!((mass.inertia[i][j]-expected).abs()<=p.linear()*mass.volume*(x+y+z));
            }}
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(16))]
        #[test]
        fn analytic_curved_solids_match_closed_form_mass_in_random_frames(
            r in 0.2f64..5.0,
            h in 0.2f64..6.0,
            ox in -15.0f64..15.0,
            oy in -15.0f64..15.0,
            oz in -15.0f64..15.0,
            ax in -1.0f64..1.0,
            ay in -1.0f64..1.0,
            az in 0.1f64..1.0,
        ) {
            let p = Precision::DEFAULT;
            let f = Frame::from_axis(Point3::new(ox, oy, oz), Vec3::new(ax, ay, az), &p).unwrap();
            let mut model = Model::new(p);

            // Cylinder
            let cyl = crate::body_create_solid_cylinder(&mut model, r, h, &f).unwrap();
            let mc = body_ask_mass_properties(&model, cyl).unwrap();
            let vc = PI * r * r * h;
            let ac = 2.0 * PI * r * (r + h);
            prop_assert!((mc.volume - vc).abs() <= p.linear() * 64.0 * ac);
            prop_assert!((mc.surface_area - ac).abs() <= p.linear() * 64.0 * ac);
            prop_assert!(mc.centroid.distance(f.origin() + f.z() * (0.5 * h)) <= p.linear() * 64.0);

            // Pointed Cone
            let cone = crate::body_create_solid_cone(&mut model, r, 0.0, h, &f).unwrap();
            let mk = body_ask_mass_properties(&model, cone).unwrap();
            let vk = PI * r * r * h / 3.0;
            let ak = PI * r * (r + r.hypot(h));
            prop_assert!((mk.volume - vk).abs() <= p.linear() * 64.0 * ak);
            prop_assert!((mk.surface_area - ak).abs() <= p.linear() * 64.0 * ak);
            prop_assert!(mk.centroid.distance(f.origin() + f.z() * (0.25 * h)) <= p.linear() * 64.0);

            // Sphere
            let sph = crate::body_create_solid_sphere(&mut model, r, &f).unwrap();
            let ms = body_ask_mass_properties(&model, sph).unwrap();
            let vs = 4.0 * PI * r * r * r / 3.0;
            let a_sph = 4.0 * PI * r * r;
            prop_assert!((ms.volume - vs).abs() <= p.linear() * 128.0 * a_sph);
            prop_assert!((ms.surface_area - a_sph).abs() <= p.linear() * 128.0 * a_sph);
            prop_assert!(ms.centroid.distance(f.origin()) <= p.linear() * 64.0);

            // Torus
            let major = r * 2.5;
            let minor = r * 0.6;
            let tor = crate::body_create_solid_torus(&mut model, major, minor, &f).unwrap();
            let mt = body_ask_mass_properties(&model, tor).unwrap();
            let vt = 2.0 * PI * PI * major * minor * minor;
            let at = 4.0 * PI * PI * major * minor;
            prop_assert!((mt.volume - vt).abs() <= p.linear() * 128.0 * at);
            prop_assert!((mt.surface_area - at).abs() <= p.linear() * 128.0 * at);
            prop_assert!(mt.centroid.distance(f.origin()) <= p.linear() * 64.0);
        }
    }

    #[test]
    fn thin_rod_keeps_small_axial_inertia() {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);
        let width = p.linear() * 10.0;
        let body =
            crate::body_create_solid_block(&mut model, 100.0, width, width, &Frame::WORLD).unwrap();
        let mass = body_ask_mass_properties(&model, body).unwrap();
        let expected = mass.volume * width * width / 6.0;
        assert!((mass.inertia[0][0] - expected).abs() <= expected * p.angular());
    }

    #[test]
    fn inverted_face_sense_is_not_positive_material_area() {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);
        let body =
            crate::body_create_solid_block(&mut model, 2.0, 3.0, 4.0, &Frame::WORLD).unwrap();
        let face = model.body_faces(body).unwrap()[0];
        let reversed = model.face(face).unwrap().sense.reversed();
        model.raw().face_mut(face).unwrap().sense = reversed;
        assert!(body_ask_mass_properties(&model, body).is_err());
    }

    #[test]
    fn cavities_and_face_holes_have_material_mass_without_meshes() {
        let p = Precision::DEFAULT;
        let cavity = gensolid_step::read_solids(
            include_str!("../../gensolid-step/tests/fixtures/hollow_block.step"),
            p,
        )
        .unwrap();
        let body = cavity.bodies().next().unwrap();
        let mass = body_ask_mass_properties(&cavity, body).unwrap();
        assert!((mass.volume - 168.0).abs() <= p.linear() * mass.surface_area);
        let holes = gensolid_step::read_solids(
            include_str!("../../gensolid-step/tests/fixtures/block_with_hole.step"),
            p,
        )
        .unwrap();
        let body = holes.bodies().next().unwrap();
        let mass = body_ask_mass_properties(&holes, body).unwrap();
        assert!((mass.volume - 20.0).abs() <= p.linear() * mass.surface_area);
    }
}
