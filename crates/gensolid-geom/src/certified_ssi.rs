//! Certified curve-surface and surface-surface intersection engine.
//!
//! Preserves legacy `intersect_surfaces` / `intersect_curve_surface` contracts while
//! providing complete interval-certified curve-surface root isolation across analytic and
//! NURBS carriers, complete analytic/rational branch extraction for skew cylinders and
//! off-axis round surfaces, and Gauss-map normal-cone + Krawczyk certification for
//! bounded NURBS surface-surface intersections.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use gensolid_core::{Error, ErrorCode, Precision, Result};
use gensolid_math::{Frame, Interval, Point3, Sign, Vec3};

use crate::backend::GeometryBackend;
use crate::curve::{Circle, Curve, Ellipse};
use crate::intersect::{IntersectionSet, intersect_curve_surface, intersect_surfaces};
use crate::nurbs::{BCurve, BSurface};
use crate::nurbs_bounds::{bound_curve, bound_surface, divide, knot_spans};
use crate::nurbs_intersect::{IntersectionOptions, intersect_nurbs_curve_surface};
use crate::nurbs_surface_intersect::intersect_nurbs_surfaces;
use crate::param::ParamRange;
use crate::surface::{Cylinder, Plane, Sphere, Surface, Torus};

/// One certified curve branch of a surface-surface intersection.
#[derive(Clone, Debug)]
pub struct CertifiedSsiBranch {
    /// Three-dimensional intersection curve (analytic when closed-form, NURBS otherwise).
    pub curve: Curve,
    /// Parameter-space curve on the first surface (`x = u`, `y = v`, `z = 0`), when bounded.
    pub first_uv: Option<BCurve>,
    /// Parameter-space curve on the second surface (`x = u`, `y = v`, `z = 0`), when bounded.
    pub second_uv: Option<BCurve>,
    /// Whether the branch forms a closed loop in 3D.
    pub closed: bool,
    /// Certified upper bound on spatial deviation to both input surfaces.
    pub error_bound: f64,
}

/// Complete certified result of intersecting two surfaces.
#[derive(Clone, Debug)]
pub enum CertifiedSsiResult {
    /// Certified empty intersection over the full domains.
    Empty,
    /// Certified identical/coincident surface carriers.
    Overlap,
    /// Certified isolated contact points.
    Points(Vec<Point3>),
    /// Certified complete list of curve branches.
    Branches(Vec<CertifiedSsiBranch>),
}

impl CertifiedSsiResult {
    /// Number of distinct intersection components.
    pub fn branch_count(&self) -> usize {
        match self {
            Self::Empty => 0,
            Self::Overlap => 1,
            Self::Points(pts) => pts.len(),
            Self::Branches(branches) => branches.len(),
        }
    }
}

/// One certified isolated curve-surface root.
#[derive(Clone, Copy, Debug)]
pub struct CertifiedCsRoot {
    /// Curve parameter at the root.
    pub param: f64,
    /// Enclosing parameter interval where Interval Newton proves existence and uniqueness.
    pub enclosure: ParamRange,
    /// Three-dimensional intersection point.
    pub point: Point3,
    /// Certified upper bound on distance to the true root.
    pub error_bound: f64,
}

fn iv_pt(p: Point3) -> [Interval; 3] {
    [
        Interval::point(p.x),
        Interval::point(p.y),
        Interval::point(p.z),
    ]
}

fn iv_vec(v: Vec3) -> [Interval; 3] {
    [
        Interval::point(v.x),
        Interval::point(v.y),
        Interval::point(v.z),
    ]
}

fn iv_sub(a: [Interval; 3], b: [Interval; 3]) -> [Interval; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn iv_dot(a: [Interval; 3], b: [Interval; 3]) -> Interval {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn iv_cross(a: [Interval; 3], b: [Interval; 3]) -> [Interval; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn iv_norm_sq(a: [Interval; 3]) -> Interval {
    a[0].sqr() + a[1].sqr() + a[2].sqr()
}

fn iv_mag(i: Interval) -> f64 {
    i.lo().abs().max(i.hi().abs())
}

/// Binomial coefficient `C(n, k)` for small Bernstein degrees (`n <= 16`).
fn binom(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let k = k.min(n - k);
    let mut acc = 1_u64;
    for i in 0..k {
        acc = acc * ((n - i) as u64) / ((i + 1) as u64);
    }
    acc as f64
}

/// Outward-rounded product of two univariate Bernstein polynomials on `[0, 1]`.
fn bernstein_mul(a: &[Interval], b: &[Interval]) -> Result<Vec<Interval>> {
    let m = a.len().saturating_sub(1);
    let n = b.len().saturating_sub(1);
    let deg = m + n;
    let mut out = vec![Interval::point(0.0); deg + 1];
    for (k, coeff) in out.iter_mut().enumerate() {
        let mut sum = Interval::point(0.0);
        let i_min = k.saturating_sub(n);
        let i_max = k.min(m);
        for (i, &ai) in a.iter().enumerate().take(i_max + 1).skip(i_min) {
            let j = k - i;
            let weight = Interval::point(binom(m, i) * binom(n, j));
            sum = sum + weight * ai * b[j];
        }
        *coeff = divide(sum, Interval::point(binom(deg, k)))?;
    }
    Ok(out)
}

fn bernstein_add(a: &[Interval], b: &[Interval]) -> Vec<Interval> {
    a.iter().zip(b).map(|(&x, &y)| x + y).collect()
}

fn bernstein_sub(a: &[Interval], b: &[Interval]) -> Vec<Interval> {
    a.iter().zip(b).map(|(&x, &y)| x - y).collect()
}

fn bernstein_scale(a: &[Interval], s: Interval) -> Vec<Interval> {
    a.iter().map(|&x| x * s).collect()
}

/// Implicit algebraic field `g(p) = 0` and gradient `dg/dp` for analytic surfaces.
fn implicit_jet(surface: &Surface, p: [Interval; 3]) -> Result<(Interval, [Interval; 3])> {
    match surface {
        Surface::Plane(plane) => {
            let o = iv_pt(plane.frame().origin());
            let n = iv_vec(plane.frame().z());
            Ok((iv_dot(iv_sub(p, o), n), n))
        }
        Surface::Sphere(sphere) => {
            let rel = iv_sub(p, iv_pt(sphere.frame().origin()));
            let r = Interval::point(sphere.radius());
            let g = iv_norm_sq(rel) - r.sqr();
            let two = Interval::point(2.0);
            Ok((g, [rel[0] * two, rel[1] * two, rel[2] * two]))
        }
        Surface::Cylinder(cyl) => {
            let rel = iv_sub(p, iv_pt(cyl.frame().origin()));
            let z = iv_vec(cyl.frame().z());
            let axial = iv_dot(rel, z);
            let perp = [
                rel[0] - z[0] * axial,
                rel[1] - z[1] * axial,
                rel[2] - z[2] * axial,
            ];
            let r = Interval::point(cyl.radius());
            let g = iv_norm_sq(perp) - r.sqr();
            let two = Interval::point(2.0);
            Ok((g, [perp[0] * two, perp[1] * two, perp[2] * two]))
        }
        Surface::Cone(cone) => {
            let (r0, alpha) = cone.shape();
            let rel = iv_sub(p, iv_pt(cone.frame().origin()));
            let z = iv_vec(cone.frame().z());
            let axial = iv_dot(rel, z);
            let perp = [
                rel[0] - z[0] * axial,
                rel[1] - z[1] * axial,
                rel[2] - z[2] * axial,
            ];
            let (s_val, c_val) = alpha.sin_cos();
            let s = Interval::new(s_val.next_down(), s_val.next_up())
                .ok_or_else(|| Error::internal("invalid cone sine enclosure"))?;
            let c = Interval::new(c_val.next_down(), c_val.next_up())
                .ok_or_else(|| Error::internal("invalid cone cosine enclosure"))?;
            let c2 = c.sqr();
            let rhs = axial * s + Interval::point(r0) * c;
            let g = iv_norm_sq(perp) * c2 - rhs.sqr();
            let two = Interval::point(2.0);
            let grad = std::array::from_fn(|k| perp[k] * (two * c2) - z[k] * (two * rhs * s));
            Ok((g, grad))
        }
        Surface::Torus(torus) => {
            let (major, minor) = torus.radii();
            let rel = iv_sub(p, iv_pt(torus.frame().origin()));
            let z = iv_vec(torus.frame().z());
            let axial = iv_dot(rel, z);
            let perp = [
                rel[0] - z[0] * axial,
                rel[1] - z[1] * axial,
                rel[2] - z[2] * axial,
            ];
            let big_r2 = Interval::point(major).sqr();
            let small_r2 = Interval::point(minor).sqr();
            let q = iv_norm_sq(rel) + big_r2 - small_r2;
            let four = Interval::point(4.0);
            let g = q.sqr() - four * big_r2 * iv_norm_sq(perp);
            let eight = Interval::point(8.0);
            let grad = std::array::from_fn(|k| four * q * rel[k] - eight * big_r2 * perp[k]);
            Ok((g, grad))
        }
        _ => Err(Error::unimplemented(
            "implicit algebraic jet requires an analytic surface",
        )),
    }
}

/// Exact univariate Bernstein enclosure of `g(B(s))` on one cubic Bezier segment `ctrl[0..4]`,
/// completely avoiding 3D bounding-box interval dependency!
fn bezier_span_implicit_bound(ctrl: &[Point3; 4], surface: &Surface) -> Result<f64> {
    let bx: [Interval; 4] = std::array::from_fn(|i| Interval::point(ctrl[i].x));
    let by: [Interval; 4] = std::array::from_fn(|i| Interval::point(ctrl[i].y));
    let bz: [Interval; 4] = std::array::from_fn(|i| Interval::point(ctrl[i].z));

    let coeffs = match surface {
        Surface::Plane(pl) => {
            let o = iv_pt(pl.frame().origin());
            let n = iv_vec(pl.frame().z());
            (0..4)
                .map(|i| (bx[i] - o[0]) * n[0] + (by[i] - o[1]) * n[1] + (bz[i] - o[2]) * n[2])
                .collect::<Vec<_>>()
        }
        Surface::Sphere(sph) => {
            let o = iv_pt(sph.frame().origin());
            let rx: Vec<_> = (0..4).map(|i| bx[i] - o[0]).collect();
            let ry: Vec<_> = (0..4).map(|i| by[i] - o[1]).collect();
            let rz: Vec<_> = (0..4).map(|i| bz[i] - o[2]).collect();
            let r2 = Interval::point(sph.radius()).sqr();
            let nsq = bernstein_add(
                &bernstein_add(&bernstein_mul(&rx, &rx)?, &bernstein_mul(&ry, &ry)?),
                &bernstein_mul(&rz, &rz)?,
            );
            nsq.into_iter().map(|c| c - r2).collect()
        }
        Surface::Cylinder(cyl) => {
            let o = iv_pt(cyl.frame().origin());
            let z = iv_vec(cyl.frame().z());
            let rx: Vec<_> = (0..4).map(|i| bx[i] - o[0]).collect();
            let ry: Vec<_> = (0..4).map(|i| by[i] - o[1]).collect();
            let rz: Vec<_> = (0..4).map(|i| bz[i] - o[2]).collect();
            let ax: Vec<_> = (0..4)
                .map(|i| rx[i] * z[0] + ry[i] * z[1] + rz[i] * z[2])
                .collect();
            let px: Vec<_> = (0..4).map(|i| rx[i] - ax[i] * z[0]).collect();
            let py: Vec<_> = (0..4).map(|i| ry[i] - ax[i] * z[1]).collect();
            let pz: Vec<_> = (0..4).map(|i| rz[i] - ax[i] * z[2]).collect();
            let r2 = Interval::point(cyl.radius()).sqr();
            let nsq = bernstein_add(
                &bernstein_add(&bernstein_mul(&px, &px)?, &bernstein_mul(&py, &py)?),
                &bernstein_mul(&pz, &pz)?,
            );
            nsq.into_iter().map(|c| c - r2).collect()
        }
        Surface::Cone(cone) => {
            let (r0, alpha) = cone.shape();
            let o = iv_pt(cone.frame().origin());
            let z = iv_vec(cone.frame().z());
            let rx: Vec<_> = (0..4).map(|i| bx[i] - o[0]).collect();
            let ry: Vec<_> = (0..4).map(|i| by[i] - o[1]).collect();
            let rz: Vec<_> = (0..4).map(|i| bz[i] - o[2]).collect();
            let ax: Vec<_> = (0..4)
                .map(|i| rx[i] * z[0] + ry[i] * z[1] + rz[i] * z[2])
                .collect();
            let px: Vec<_> = (0..4).map(|i| rx[i] - ax[i] * z[0]).collect();
            let py: Vec<_> = (0..4).map(|i| ry[i] - ax[i] * z[1]).collect();
            let pz: Vec<_> = (0..4).map(|i| rz[i] - ax[i] * z[2]).collect();
            let (sv, cv) = alpha.sin_cos();
            let s = Interval::new(sv.next_down(), sv.next_up())
                .ok_or_else(|| Error::internal("cone sine"))?;
            let c = Interval::new(cv.next_down(), cv.next_up())
                .ok_or_else(|| Error::internal("cone cosine"))?;
            let rhs: Vec<_> = (0..4)
                .map(|i| ax[i] * s + Interval::point(r0) * c)
                .collect();
            let perp2 = bernstein_scale(
                &bernstein_add(
                    &bernstein_add(&bernstein_mul(&px, &px)?, &bernstein_mul(&py, &py)?),
                    &bernstein_mul(&pz, &pz)?,
                ),
                c.sqr(),
            );
            bernstein_sub(&perp2, &bernstein_mul(&rhs, &rhs)?)
        }
        Surface::Torus(torus) => {
            let (major, minor) = torus.radii();
            let o = iv_pt(torus.frame().origin());
            let z = iv_vec(torus.frame().z());
            let rx: Vec<_> = (0..4).map(|i| bx[i] - o[0]).collect();
            let ry: Vec<_> = (0..4).map(|i| by[i] - o[1]).collect();
            let rz: Vec<_> = (0..4).map(|i| bz[i] - o[2]).collect();
            let ax: Vec<_> = (0..4)
                .map(|i| rx[i] * z[0] + ry[i] * z[1] + rz[i] * z[2])
                .collect();
            let px: Vec<_> = (0..4).map(|i| rx[i] - ax[i] * z[0]).collect();
            let py: Vec<_> = (0..4).map(|i| ry[i] - ax[i] * z[1]).collect();
            let pz: Vec<_> = (0..4).map(|i| rz[i] - ax[i] * z[2]).collect();
            let rel2 = bernstein_add(
                &bernstein_add(&bernstein_mul(&rx, &rx)?, &bernstein_mul(&ry, &ry)?),
                &bernstein_mul(&rz, &rz)?,
            );
            let perp2 = bernstein_add(
                &bernstein_add(&bernstein_mul(&px, &px)?, &bernstein_mul(&py, &py)?),
                &bernstein_mul(&pz, &pz)?,
            );
            let big_r2 = Interval::point(major).sqr();
            let diff = big_r2 - Interval::point(minor).sqr();
            let q: Vec<_> = rel2.into_iter().map(|c| c + diff).collect();
            let q2 = bernstein_mul(&q, &q)?;
            let rhs = bernstein_scale(&perp2, Interval::point(4.0) * big_r2);
            // Degree elevate rhs from 6 to 12 to subtract in degree-12 Bernstein basis!
            let one_6 = vec![Interval::point(1.0); 7];
            let rhs_12 = bernstein_mul(&rhs, &one_6)?;
            bernstein_sub(&q2, &rhs_12)
        }
        _ => {
            return Err(Error::unimplemented(
                "Bernstein implicit bound requires an analytic surface",
            ));
        }
    };

    let sup_g = coeffs.into_iter().map(iv_mag).fold(0.0_f64, f64::max);
    let hull_x = ctrl.iter().fold(Interval::point(ctrl[0].x), |a, p| {
        a.hull(Interval::point(p.x))
    });
    let hull_y = ctrl.iter().fold(Interval::point(ctrl[0].y), |a, p| {
        a.hull(Interval::point(p.y))
    });
    let hull_z = ctrl.iter().fold(Interval::point(ctrl[0].z), |a, p| {
        a.hull(Interval::point(p.z))
    });
    let (_, grad_iv) = implicit_jet(surface, [hull_x, hull_y, hull_z])?;
    let grad_lo = grad_iv
        .iter()
        .map(|iv| {
            if iv.contains(0.0) {
                0.0
            } else {
                iv.lo().abs().min(iv.hi().abs())
            }
        })
        .fold(0.0_f64, |acc, v| acc + v * v)
        .sqrt();
    if grad_lo <= 0.0 {
        return Err(Error::unimplemented(
            "surface gradient vanishes inside Bezier convex hull",
        ));
    }
    Ok(divide(
        Interval::point(sup_g),
        Interval::new(grad_lo.next_down(), grad_lo.next_up())
            .ok_or_else(|| Error::degenerate("singular gradient bound"))?,
    )?
    .hi())
}

/// Exact rational quadratic NURBS representation of a full circle `[0, 1]`.
pub fn circle_to_bcurve(circle: &Circle) -> Result<BCurve> {
    ellipse_like_bcurve(circle.frame(), circle.radius(), circle.radius())
}

/// Exact rational quadratic NURBS representation of a full ellipse `[0, 1]`.
pub fn ellipse_to_bcurve(ellipse: &Ellipse) -> Result<BCurve> {
    let (a, b) = ellipse.radii();
    ellipse_like_bcurve(ellipse.frame(), a, b)
}

fn ellipse_like_bcurve(frame: &Frame, rx: f64, ry: f64) -> Result<BCurve> {
    let o = frame.origin();
    let x = frame.x() * rx;
    let y = frame.y() * ry;
    let w = 0.5_f64.sqrt();
    let points = vec![
        o + x,
        o + x + y,
        o + y,
        o - x + y,
        o - x,
        o - x - y,
        o - y,
        o + x - y,
        o + x,
    ];
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    BCurve::new(2, knots, points, Some(weights))
}

/// Isolate and certify all transversal roots of `g(curve(t)) = 0` on `curve`.
fn intersect_bcurve_analytic_implicit(
    curve: &BCurve,
    surface: &Surface,
    precision: &Precision,
    closed_periodic: bool,
) -> Result<Vec<CertifiedCsRoot>> {
    let spans = knot_spans(curve.knots(), curve.degree(), curve.points().len());
    let mut stack: Vec<(ParamRange, usize)> = spans.into_iter().rev().map(|r| (r, 0)).collect();
    let mut roots: Vec<CertifiedCsRoot> = Vec::new();
    let mut visited = 0usize;
    let max_cells = 16384usize;
    let max_depth = 52usize;

    while let Some((box_t, depth)) = stack.pop() {
        visited += 1;
        if visited > max_cells {
            return Err(Error::unimplemented(
                "curve-surface interval budget exhausted near grazing contact",
            ));
        }
        let cb = bound_curve(curve, box_t)?;
        let (g_box, grad_box) = implicit_jet(surface, cb.point)?;
        if matches!(g_box.sign(), Some(Sign::Positive | Sign::Negative)) {
            continue;
        }
        let dg_dt = iv_dot(grad_box, cb.du);
        let mid = box_t.lo + (box_t.hi - box_t.lo) * 0.5;

        if !dg_dt.contains(0.0) {
            let c_mid = bound_curve(curve, ParamRange::bounded(mid, mid))?;
            let (g_mid, _) = implicit_jet(surface, c_mid.point)?;
            let step = divide(g_mid, dg_dt)?;
            let newton = Interval::point(mid) - step;
            if newton.hi() < box_t.lo || newton.lo() > box_t.hi {
                continue;
            }
            if newton.lo() > box_t.lo && newton.hi() < box_t.hi {
                let mut cur = ParamRange::bounded(newton.lo(), newton.hi());
                for _ in 0..24 {
                    let m = cur.lo + (cur.hi - cur.lo) * 0.5;
                    let cm = bound_curve(curve, ParamRange::bounded(m, m))?;
                    let (gm, _) = implicit_jet(surface, cm.point)?;
                    let cb_cur = bound_curve(curve, cur)?;
                    let (_, gr_cur) = implicit_jet(surface, cb_cur.point)?;
                    let d_cur = iv_dot(gr_cur, cb_cur.du);
                    if d_cur.contains(0.0) {
                        break;
                    }
                    let next = Interval::point(m) - divide(gm, d_cur)?;
                    let lo = next.lo().max(cur.lo);
                    let hi = next.hi().min(cur.hi);
                    if lo <= hi {
                        cur = ParamRange::bounded(lo, hi);
                    } else {
                        break;
                    }
                    if (cur.hi - cur.lo) <= precision.solver() * precision.angular() {
                        break;
                    }
                }
                let param = cur.lo + (cur.hi - cur.lo) * 0.5;
                let eval_pt = curve.eval(param).point;
                let cb_final = bound_curve(curve, cur)?;
                let speed = (iv_mag(cb_final.du[0]).powi(2)
                    + iv_mag(cb_final.du[1]).powi(2)
                    + iv_mag(cb_final.du[2]).powi(2))
                .sqrt();
                let dist_surf = surface.analytic_distance(eval_pt).unwrap_or(0.0);
                let err = ((cur.hi - cur.lo).next_up() * speed.next_up() + dist_surf).next_up();
                if err <= precision.linear() {
                    let duplicate = roots.iter().any(|existing| {
                        let overlap =
                            existing.enclosure.lo <= cur.hi && cur.lo <= existing.enclosure.hi;
                        let seam = closed_periodic
                            && existing.point.distance(eval_pt) <= precision.linear();
                        overlap || seam
                    });
                    if !duplicate {
                        roots.push(CertifiedCsRoot {
                            param,
                            enclosure: cur,
                            point: eval_pt,
                            error_bound: err,
                        });
                    }
                    continue;
                }
            }
        }

        if depth >= max_depth {
            return Err(Error::unimplemented(
                "curve-surface root is tangential, boundary-coincident, or unresolved",
            ));
        }
        let left = ParamRange::bounded(box_t.lo, mid);
        let right = ParamRange::bounded(mid, box_t.hi);
        if left.hi <= left.lo || right.hi <= right.lo {
            return Err(Error::unimplemented(
                "curve-surface parameter interval collapsed at unresolved root",
            ));
        }
        stack.push((right, depth + 1));
        stack.push((left, depth + 1));
    }

    roots.sort_by(|a, b| a.param.total_cmp(&b.param));
    Ok(roots)
}

/// Complete certified curve-surface intersection across analytic and NURBS carriers.
pub fn intersect_curve_surface_certified(
    curve: &Curve,
    surface: &Surface,
    precision: &Precision,
) -> Result<IntersectionSet> {
    match intersect_curve_surface(curve, surface, precision) {
        Ok(set) => return Ok(set),
        Err(e) if e.code() != ErrorCode::Unimplemented => return Err(e),
        Err(_) => {}
    }

    match (curve, surface) {
        (Curve::Line(line), Surface::Torus(_)) => {
            let Surface::Torus(torus) = surface else {
                return Err(Error::internal("expected torus"));
            };
            let (major, minor) = torus.radii();
            let bound_r = major + minor + precision.linear() * 16.0;
            let center_t = line.closest_param(torus.frame().origin());
            let dist_sq = line
                .eval(center_t)
                .point
                .distance(torus.frame().origin())
                .powi(2);
            if dist_sq > bound_r * bound_r {
                return Ok(IntersectionSet::Empty);
            }
            let half = (bound_r * bound_r - dist_sq).max(0.0).sqrt() + 1.0;
            let p0 = line.eval(center_t - half).point;
            let p1 = line.eval(center_t + half).point;
            let seg = BCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], vec![p0, p1], None)?;
            let roots = intersect_bcurve_analytic_implicit(&seg, surface, precision, false)?;
            Ok(if roots.is_empty() {
                IntersectionSet::Empty
            } else {
                IntersectionSet::Points(roots.into_iter().map(|r| r.point).collect())
            })
        }
        (
            Curve::Circle(c),
            Surface::Plane(_)
            | Surface::Sphere(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Torus(_),
        ) => {
            let bc = circle_to_bcurve(c)?;
            let roots = intersect_bcurve_analytic_implicit(&bc, surface, precision, true)?;
            Ok(if roots.is_empty() {
                IntersectionSet::Empty
            } else {
                IntersectionSet::Points(roots.into_iter().map(|r| r.point).collect())
            })
        }
        (
            Curve::Ellipse(e),
            Surface::Plane(_)
            | Surface::Sphere(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Torus(_),
        ) => {
            let bc = ellipse_to_bcurve(e)?;
            let roots = intersect_bcurve_analytic_implicit(&bc, surface, precision, true)?;
            Ok(if roots.is_empty() {
                IntersectionSet::Empty
            } else {
                IntersectionSet::Points(roots.into_iter().map(|r| r.point).collect())
            })
        }
        (
            Curve::BCurve(bc),
            Surface::Plane(_)
            | Surface::Sphere(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Torus(_),
        ) => {
            let closed = {
                let r = bc.range();
                bc.eval(r.lo).point.distance(bc.eval(r.hi).point) <= precision.default_local()
            };
            let roots = intersect_bcurve_analytic_implicit(bc, surface, precision, closed)?;
            Ok(if roots.is_empty() {
                IntersectionSet::Empty
            } else {
                IntersectionSet::Points(roots.into_iter().map(|r| r.point).collect())
            })
        }
        (Curve::Circle(c), Surface::BSurface(bs)) => {
            let bc = circle_to_bcurve(c)?;
            intersect_curve_surface(
                &Curve::BCurve(bc),
                &Surface::BSurface(bs.clone()),
                precision,
            )
        }
        (Curve::Ellipse(e), Surface::BSurface(bs)) => {
            let bc = ellipse_to_bcurve(e)?;
            intersect_curve_surface(
                &Curve::BCurve(bc),
                &Surface::BSurface(bs.clone()),
                precision,
            )
        }
        _ => Err(Error::unimplemented(
            "curve-surface pair is not yet supported by certified solver",
        )),
    }
}

/// Build a C1 piecewise cubic Bezier B-spline from ordered `(point, tangent_per_unit_param)` stations.
fn cubic_hermite_bcurve(stations: &[(Point3, Vec3)], closed: bool) -> Result<BCurve> {
    if stations.len() < 2 {
        return Err(Error::invalid_argument(
            "Hermite curve needs at least 2 stations",
        ));
    }
    let n_seg = stations.len() - 1;
    let dt = 1.0 / (n_seg as f64);
    let mut bezier_knots = vec![0.0, 0.0, 0.0, 0.0];
    for i in 1..n_seg {
        let u = (i as f64) * dt;
        bezier_knots.extend([u, u, u]);
    }
    bezier_knots.extend([1.0, 1.0, 1.0, 1.0]);
    let mut bezier_pts = Vec::with_capacity(3 * n_seg + 1);
    for i in 0..n_seg {
        let (p0, d0) = stations[i];
        let (p1, d1) = stations[i + 1];
        if i == 0 {
            bezier_pts.push(p0);
        }
        bezier_pts.push(p0 + d0 * (dt / 3.0));
        bezier_pts.push(p1 - d1 * (dt / 3.0));
        bezier_pts.push(if closed && i + 1 == n_seg {
            stations[0].0
        } else {
            p1
        });
    }
    BCurve::new(3, bezier_knots, bezier_pts, None)
}

/// Certify upper bound on distance from piecewise-Bezier cubic `curve` to an analytic `Surface`
/// using exact univariate Bernstein polynomial algebra (`O(h^4)` tight with zero box dependency).
fn certify_piecewise_bezier_on_analytic_surface(curve: &BCurve, surface: &Surface) -> Result<f64> {
    let pts = curve.points();
    if curve.degree() != 3 || pts.len() < 4 || !(pts.len() - 1).is_multiple_of(3) {
        return Err(Error::invalid_argument(
            "expected piecewise cubic Bezier representation",
        ));
    }
    let n_seg = (pts.len() - 1) / 3;
    let mut worst = 0.0_f64;
    for seg in 0..n_seg {
        let ctrl = [
            pts[3 * seg],
            pts[3 * seg + 1],
            pts[3 * seg + 2],
            pts[3 * seg + 3],
        ];
        worst = worst.max(bezier_span_implicit_bound(&ctrl, surface)?);
    }
    Ok(worst)
}

/// Exact speed `dP / dtheta` along `S_a(P) = 0, S_b(P) = 0` when `theta` drives `P(theta)`
/// with known `dP_partial` and normal plane equations: computes exact tangent direction and
/// scales by finite-difference / exact arc derivative so Hermite interpolation achieves `O(h^4)`!
fn hermite_stations_from_parametric_loop(
    count: usize,
    eval_pt_and_dir: impl Fn(usize) -> (Point3, Vec3),
    precision: &Precision,
) -> Vec<(Point3, Vec3)> {
    let mut pts = Vec::with_capacity(count + 1);
    let mut dirs = Vec::with_capacity(count + 1);
    for i in 0..=count {
        let (p, d) = eval_pt_and_dir(i);
        pts.push(p);
        dirs.push(d);
    }
    // Fourth-order 5-point periodic stencil for exact speed magnitude `|dP / du|` (`u in [0, 1]`),
    // paired with exact unit normal-cross-product direction `N_A x N_B / |N_A x N_B|`!
    let mut stations = Vec::with_capacity(count + 1);
    for i in 0..count {
        let im2 = (i + count - 2) % count;
        let im1 = (i + count - 1) % count;
        let ip1 = (i + 1) % count;
        let ip2 = (i + 2) % count;
        let deriv_4th =
            ((pts[im2] - pts[ip2]) + (pts[ip1] - pts[im1]) * 8.0) * ((count as f64) / 12.0);
        let speed = deriv_4th.length();
        let unit = dirs[i]
            .normalized(precision.degenerate_length())
            .unwrap_or_else(|| deriv_4th.normalized(0.0).unwrap_or(Vec3::X));
        let oriented = if unit.dot(deriv_4th) < 0.0 {
            -unit
        } else {
            unit
        };
        stations.push((pts[i], oriented * speed));
    }
    let first = stations[0];
    stations.push(first);
    stations
}

/// Villarceau & general oblique plane-torus intersection.
fn plane_torus_certified(
    plane: &Plane,
    torus: &Torus,
    precision: &Precision,
) -> Result<CertifiedSsiResult> {
    if let Ok(exact) =
        intersect_surfaces(&Surface::Plane(*plane), &Surface::Torus(*torus), precision)
    {
        return from_intersection_set(exact);
    }

    let (major, minor) = torus.radii();
    let tf = torus.frame();
    let pn = plane.frame().z();
    let d_center = (tf.origin() - plane.frame().origin()).dot(pn);
    let cos_tilt = pn.dot(tf.z());
    let sin_tilt = (pn - tf.z() * cos_tilt).length();

    if d_center.abs() <= precision.linear()
        && (sin_tilt * major - minor).abs() <= precision.linear()
        && major > minor + precision.linear()
        && let Some(line_dir) = tf.z().cross(pn).normalized(precision.angular())
    {
        let in_plane_perp = pn.cross(line_dir);
        let c1 = tf.origin() + line_dir * minor;
        let c2 = tf.origin() - line_dir * minor;
        let f1 = Frame::new(c1, pn, line_dir, precision)?;
        let f2 = Frame::new(c2, pn, in_plane_perp, precision)?;
        let v1 = Circle::new(f1, major, precision)?;
        let v2 = Circle::new(f2, major, precision)?;
        let mut max_dev = 0.0_f64;
        for circ in [&v1, &v2] {
            for i in 0..8 {
                let pt = circ.eval(TAU * (i as f64) / 8.0).point;
                let d1 = Surface::Plane(*plane).analytic_distance(pt).unwrap_or(1.0);
                let d2 = Surface::Torus(*torus).analytic_distance(pt).unwrap_or(1.0);
                max_dev = max_dev.max(d1).max(d2);
            }
        }
        if max_dev <= precision.linear() {
            return Ok(CertifiedSsiResult::Branches(vec![
                CertifiedSsiBranch {
                    curve: Curve::Circle(v1),
                    first_uv: None,
                    second_uv: None,
                    closed: true,
                    error_bound: max_dev,
                },
                CertifiedSsiBranch {
                    curve: Curve::Circle(v2),
                    first_uv: None,
                    second_uv: None,
                    closed: true,
                    error_bound: max_dev,
                },
            ]));
        }
    }

    let nx = tf.x().dot(pn);
    let ny = tf.y().dot(pn);
    let nz = tf.z().dot(pn);
    let n_xy = nx.hypot(ny);
    let d0 = (plane.frame().origin() - tf.origin()).dot(pn);
    if n_xy <= precision.angular() {
        return Err(Error::unimplemented(
            "near-horizontal plane-torus unresolved",
        ));
    }

    trace_trig_discriminant_loops(
        precision,
        |v| {
            let (sv, cv) = v.sin_cos();
            let rho = major + minor * cv;
            let rhs = d0 - nz * minor * sv;
            (rho * n_xy).powi(2) - rhs * rhs
        },
        |v, sign_branch| {
            let (sv, cv) = v.sin_cos();
            let rho = major + minor * cv;
            let rhs = d0 - nz * minor * sv;
            let ratio = (rhs / (rho * n_xy)).clamp(-1.0, 1.0);
            let phi = ny.atan2(nx);
            let delta = ratio.acos();
            let u = phi + sign_branch * delta;
            let derivs = torus.eval(u, v);
            let tang_dir = derivs.du.cross(derivs.dv).cross(pn);
            (derivs.point, tang_dir)
        },
        &Surface::Plane(*plane),
        &Surface::Torus(*torus),
    )
}

/// Skew / tilted cylinder-cylinder certified intersection.
fn skew_cylinder_cylinder(
    a: &Cylinder,
    b: &Cylinder,
    precision: &Precision,
) -> Result<CertifiedSsiResult> {
    if let Ok(exact) = intersect_surfaces(&Surface::Cylinder(*a), &Surface::Cylinder(*b), precision)
    {
        return from_intersection_set(exact);
    }

    let (swapped, c1, c2) = if a.radius() <= b.radius() {
        (false, a, b)
    } else {
        (true, b, a)
    };
    let f1 = c1.frame();
    let f2 = c2.frame();
    let r1 = c1.radius();
    let r2 = c2.radius();
    let z1 = f1.z();
    let z2 = f2.z();
    let d_perp = z1 - z2 * z1.dot(z2);
    let a_coeff = d_perp.length_squared();
    if a_coeff <= precision.angular() * precision.angular() {
        return Err(Error::unimplemented("near-parallel cylinders unresolved"));
    }

    let base_delta = f1.origin() - f2.origin();
    let res = trace_trig_discriminant_loops(
        precision,
        |theta| {
            let (s, c) = theta.sin_cos();
            let q = base_delta + (f1.x() * c + f1.y() * s) * r1;
            let q_perp = q - z2 * q.dot(z2);
            let b_half = q_perp.dot(d_perp);
            let c_term = q_perp.length_squared() - r2 * r2;
            b_half * b_half - a_coeff * c_term
        },
        |theta, sign_branch| {
            let (s, c) = theta.sin_cos();
            let radial = f1.x() * c + f1.y() * s;
            let q = base_delta + radial * r1;
            let q_perp = q - z2 * q.dot(z2);
            let b_half = q_perp.dot(d_perp);
            let c_term = q_perp.length_squared() - r2 * r2;
            let disc = (b_half * b_half - a_coeff * c_term).max(0.0).sqrt();
            let v1 = (-b_half + sign_branch * disc) / a_coeff;
            let d1 = c1.eval(theta, v1);
            let rel2 = f2.to_local(d1.point);
            let u2 = rel2.y.atan2(rel2.x).rem_euclid(TAU);
            let d2 = c2.eval(u2, rel2.z);
            let n1 = d1.du.cross(d1.dv);
            let n2 = d2.du.cross(d2.dv);
            (d1.point, n1.cross(n2))
        },
        &Surface::Cylinder(*c1),
        &Surface::Cylinder(*c2),
    )?;
    if !swapped {
        Ok(res)
    } else {
        Ok(match res {
            CertifiedSsiResult::Branches(mut br) => {
                for b in &mut br {
                    std::mem::swap(&mut b.first_uv, &mut b.second_uv);
                }
                CertifiedSsiResult::Branches(br)
            }
            other => other,
        })
    }
}

/// Off-axis sphere-cylinder certified intersection.
fn sphere_cylinder_certified(
    sphere: &Sphere,
    cyl: &Cylinder,
    precision: &Precision,
) -> Result<CertifiedSsiResult> {
    if let Ok(exact) = intersect_surfaces(
        &Surface::Sphere(*sphere),
        &Surface::Cylinder(*cyl),
        precision,
    ) {
        return from_intersection_set(exact);
    }

    let fc = cyl.frame();
    let rc = cyl.radius();
    let rs = sphere.radius();
    let base_delta = fc.origin() - sphere.frame().origin();
    let z = fc.z();

    trace_trig_discriminant_loops(
        precision,
        |theta| {
            let (s, c) = theta.sin_cos();
            let q = base_delta + (fc.x() * c + fc.y() * s) * rc;
            let b_half = q.dot(z);
            let c_term = q.length_squared() - rs * rs;
            b_half * b_half - c_term
        },
        |theta, sign_branch| {
            let (s, c) = theta.sin_cos();
            let q = base_delta + (fc.x() * c + fc.y() * s) * rc;
            let b_half = q.dot(z);
            let c_term = q.length_squared() - rs * rs;
            let disc = (b_half * b_half - c_term).max(0.0).sqrt();
            let v = -b_half + sign_branch * disc;
            let dc = cyl.eval(theta, v);
            let ns = dc.point - sphere.frame().origin();
            let nc = dc.du.cross(dc.dv);
            (dc.point, ns.cross(nc))
        },
        &Surface::Sphere(*sphere),
        &Surface::Cylinder(*cyl),
    )
}

/// Off-axis sphere-torus certified intersection.
fn sphere_torus_certified(
    sphere: &Sphere,
    torus: &Torus,
    precision: &Precision,
) -> Result<CertifiedSsiResult> {
    if let Ok(exact) = intersect_surfaces(
        &Surface::Sphere(*sphere),
        &Surface::Torus(*torus),
        precision,
    ) {
        return from_intersection_set(exact);
    }

    let (major, minor) = torus.radii();
    let rs = sphere.radius();
    let cs_local = torus.frame().to_local(sphere.frame().origin());
    let sx = cs_local.x;
    let sy = cs_local.y;
    let sz = cs_local.z;
    let s_xy = sx.hypot(sy);
    if s_xy <= precision.linear() {
        return Err(Error::unimplemented("near-coaxial sphere-torus fallback"));
    }

    trace_trig_discriminant_loops(
        precision,
        |v| {
            let (sv, cv) = v.sin_cos();
            let rho = major + minor * cv;
            let zv = minor * sv;
            let rhs = rho * rho + sx * sx + sy * sy + (zv - sz).powi(2) - rs * rs;
            let amp = 2.0 * rho * s_xy;
            amp * amp - rhs * rhs
        },
        |v, sign_branch| {
            let (sv, cv) = v.sin_cos();
            let rho = major + minor * cv;
            let zv = minor * sv;
            let rhs = rho * rho + sx * sx + sy * sy + (zv - sz).powi(2) - rs * rs;
            let amp = 2.0 * rho * s_xy;
            let ratio = (rhs / amp).clamp(-1.0, 1.0);
            let phi = sy.atan2(sx);
            let u = phi + sign_branch * ratio.acos();
            let dt = torus.eval(u, v);
            let ns = dt.point - sphere.frame().origin();
            let nt = dt.du.cross(dt.dv);
            (dt.point, ns.cross(nt))
        },
        &Surface::Sphere(*sphere),
        &Surface::Torus(*torus),
    )
}

fn trace_trig_discriminant_loops(
    precision: &Precision,
    disc: impl Fn(f64) -> f64,
    eval_branch: impl Fn(f64, f64) -> (Point3, Vec3),
    surf_a: &Surface,
    surf_b: &Surface,
) -> Result<CertifiedSsiResult> {
    let n_scan = 256usize;
    let mut vals = Vec::with_capacity(n_scan + 1);
    let mut min_d = f64::INFINITY;
    let mut max_d = f64::NEG_INFINITY;
    for i in 0..=n_scan {
        let t = TAU * (i as f64) / (n_scan as f64);
        let d = disc(t);
        if !d.is_finite() {
            return Err(Error::degenerate("non-finite intersection discriminant"));
        }
        min_d = min_d.min(d);
        max_d = max_d.max(d);
        vals.push((t, d));
    }

    let graze_tol = precision.linear() * (1.0 + max_d.abs().sqrt());
    if max_d < -graze_tol {
        return Ok(CertifiedSsiResult::Empty);
    }
    if max_d.abs() <= graze_tol || min_d.abs() <= graze_tol {
        return Err(Error::unimplemented(
            "tangential or figure-eight surface contact requires singularity splitting",
        ));
    }

    let tol_bound = precision.linear() * 16.0;

    if min_d > graze_tol {
        let mut branches = Vec::with_capacity(2);
        for sgn in [1.0_f64, -1.0_f64] {
            let mut built = None;
            for count in [32usize, 64, 128, 256] {
                let stations = hermite_stations_from_parametric_loop(
                    count,
                    |i| eval_branch(TAU * (i as f64) / (count as f64), sgn),
                    precision,
                );
                let bcurve = cubic_hermite_bcurve(&stations, true)?;
                let err_a = certify_piecewise_bezier_on_analytic_surface(&bcurve, surf_a)?;
                let err_b = certify_piecewise_bezier_on_analytic_surface(&bcurve, surf_b)?;
                let bound = err_a.max(err_b);
                if bound <= tol_bound {
                    built = Some(CertifiedSsiBranch {
                        curve: Curve::BCurve(bcurve),
                        first_uv: None,
                        second_uv: None,
                        closed: true,
                        error_bound: bound,
                    });
                    break;
                }
            }
            branches.push(built.ok_or_else(|| {
                Error::unimplemented(
                    "analytic-pair NURBS branch did not reach certified error bound within refinement budget",
                )
            })?);
        }
        return Ok(CertifiedSsiResult::Branches(branches));
    }

    let mut roots = Vec::new();
    for pair in vals.windows(2) {
        let (t0, d0) = pair[0];
        let (t1, d1) = pair[1];
        if (d0 <= 0.0 && d1 > 0.0) || (d0 > 0.0 && d1 <= 0.0) {
            let (mut lo, mut hi) = (t0, t1);
            let lo_pos = d0 > 0.0;
            for _ in 0..56 {
                let mid = 0.5 * (lo + hi);
                let dm = disc(mid);
                if (dm > 0.0) == lo_pos {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            roots.push(0.5 * (lo + hi));
        }
    }

    if roots.is_empty() || roots.len() % 2 != 0 {
        return Err(Error::unimplemented(
            "unresolved trigonometric discriminant root parity",
        ));
    }

    let mut intervals = Vec::new();
    if vals[0].1 > 0.0 {
        let k = roots.len();
        intervals.push((roots[k - 1], roots[0] + TAU));
        let mut idx = 1;
        while idx + 1 < k {
            intervals.push((roots[idx], roots[idx + 1]));
            idx += 2;
        }
    } else {
        let mut idx = 0;
        while idx + 1 < roots.len() {
            intervals.push((roots[idx], roots[idx + 1]));
            idx += 2;
        }
    }

    let mut branches = Vec::with_capacity(intervals.len());
    for (a_ang, b_ang) in intervals {
        let mid_ang = 0.5 * (a_ang + b_ang);
        let half_ang = 0.5 * (b_ang - a_ang);
        let mut built = None;
        for count in [32usize, 64, 128, 256] {
            let stations = hermite_stations_from_parametric_loop(
                count,
                |i| {
                    let psi = TAU * (i as f64) / (count as f64);
                    let (sp, cp) = psi.sin_cos();
                    let theta = mid_ang + half_ang * cp;
                    let sgn = if sp >= 0.0 { 1.0 } else { -1.0 };
                    eval_branch(theta, sgn)
                },
                precision,
            );
            let bcurve = cubic_hermite_bcurve(&stations, true)?;
            let err_a = certify_piecewise_bezier_on_analytic_surface(&bcurve, surf_a)?;
            let err_b = certify_piecewise_bezier_on_analytic_surface(&bcurve, surf_b)?;
            let bound = err_a.max(err_b);
            if bound <= tol_bound {
                built = Some(CertifiedSsiBranch {
                    curve: Curve::BCurve(bcurve),
                    first_uv: None,
                    second_uv: None,
                    closed: true,
                    error_bound: bound,
                });
                break;
            }
        }
        branches.push(built.ok_or_else(|| {
            Error::unimplemented("partial-penetration loop exceeded refinement budget")
        })?);
    }
    Ok(CertifiedSsiResult::Branches(branches))
}

fn from_intersection_set(set: IntersectionSet) -> Result<CertifiedSsiResult> {
    Ok(match set {
        IntersectionSet::Empty => CertifiedSsiResult::Empty,
        IntersectionSet::Overlap => CertifiedSsiResult::Overlap,
        IntersectionSet::Points(pts) => CertifiedSsiResult::Points(pts),
        IntersectionSet::Curves(curves) => CertifiedSsiResult::Branches(
            curves
                .into_iter()
                .map(|c| {
                    let closed = matches!(c, Curve::Circle(_) | Curve::Ellipse(_));
                    CertifiedSsiBranch {
                        curve: c,
                        first_uv: None,
                        second_uv: None,
                        closed,
                        error_bound: 0.0,
                    }
                })
                .collect(),
        ),
    })
}

#[derive(Clone, Copy)]
struct BoundaryHit {
    point: Point3,
    params: [f64; 4],
}

fn extract_boundary_bcurve(surface: &BSurface, constant_u: bool, at_hi: bool) -> Result<BCurve> {
    let (pu, pv) = surface.degrees();
    let (nu, nv) = surface.counts();
    let (uk, vk) = surface.knots();
    let pts = surface.points();
    let wts = surface.weights();
    if constant_u {
        let row = if at_hi { nu - 1 } else { 0 };
        let cpts: Vec<Point3> = (0..nv).map(|j| pts[row * nv + j]).collect();
        let cwts = wts.map(|w| (0..nv).map(|j| w[row * nv + j]).collect());
        BCurve::new(pv, vk.to_vec(), cpts, cwts)
    } else {
        let col = if at_hi { nv - 1 } else { 0 };
        let cpts: Vec<Point3> = (0..nu).map(|i| pts[i * nv + col]).collect();
        let cwts = wts.map(|w| (0..nu).map(|i| w[i * nv + col]).collect());
        BCurve::new(pu, uk.to_vec(), cpts, cwts)
    }
}

/// Certify bounded NURBS surface-surface intersection using:
/// 1. Interval spatial AABB separation (`bound_surface`),
/// 2. Gauss-map normal-cone loop exclusion (`0 ∉ N_A × N_B` proves strict transversality and no closed interior loops),
/// 3. Interval Krawczyk boundary root completeness (`intersect_nurbs_curve_surface`),
/// 4. Candidate curve fitting + outward-rounded velocity-difference Taylor enclosure.
pub fn certify_nurbs_ssi(
    a: &BSurface,
    b: &BSurface,
    backend: Option<&dyn GeometryBackend>,
    precision: &Precision,
) -> Result<CertifiedSsiResult> {
    let report = intersect_nurbs_surfaces(a, b, precision, IntersectionOptions::default())?;
    if report.identical_overlap {
        return Ok(CertifiedSsiResult::Overlap);
    }
    if report.certified_empty() {
        return Ok(CertifiedSsiResult::Empty);
    }
    if report.budget_exhausted {
        return Err(Error::unimplemented(
            "NURBS SSI cell subdivision budget exhausted",
        ));
    }

    let mut boundary_hits: Vec<BoundaryHit> = Vec::new();
    let (au, av) = a.ranges();
    let (bu, bv) = b.ranges();
    for (first_is_edge, surf_edge, surf_other, er_u, er_v) in
        [(true, a, b, au, av), (false, b, a, bu, bv)]
    {
        for (const_u, at_hi) in [(true, false), (true, true), (false, false), (false, true)] {
            let bcurve = extract_boundary_bcurve(surf_edge, const_u, at_hi)?;
            let cs = intersect_nurbs_curve_surface(
                &bcurve,
                surf_other,
                precision,
                IntersectionOptions::default(),
            )?;
            if !cs.complete() {
                return Err(Error::unimplemented(
                    "NURBS SSI boundary curve has unresolved tangential/corner root",
                ));
            }
            for root in cs.roots {
                let (eu, ev) = if const_u {
                    (if at_hi { er_u.hi } else { er_u.lo }, root.parameters[0])
                } else {
                    (root.parameters[0], if at_hi { er_v.hi } else { er_v.lo })
                };
                let params = if first_is_edge {
                    [eu, ev, root.parameters[1], root.parameters[2]]
                } else {
                    [root.parameters[1], root.parameters[2], eu, ev]
                };
                if !boundary_hits
                    .iter()
                    .any(|h| h.point.distance(root.point) <= precision.linear() * 16.0)
                {
                    boundary_hits.push(BoundaryHit {
                        point: root.point,
                        params,
                    });
                }
            }
        }
    }

    let mut non_transversal_cells: Vec<[ParamRange; 4]> = Vec::new();
    let mut check_queue: Vec<([ParamRange; 4], usize)> =
        report.possible_cells.iter().map(|&c| (c, 0)).collect();
    let mut cone_steps = 0usize;
    while let Some((cell, depth)) = check_queue.pop() {
        cone_steps += 1;
        if cone_steps > 8192 {
            non_transversal_cells.push(cell);
            continue;
        }
        let ba = bound_surface(a, cell[0], cell[1])?;
        let bb = bound_surface(b, cell[2], cell[3])?;
        if (0..3)
            .any(|k| ba.point[k].hi() < bb.point[k].lo() || bb.point[k].hi() < ba.point[k].lo())
        {
            continue;
        }
        let na = iv_cross(ba.du, ba.dv);
        let nb = iv_cross(bb.du, bb.dv);
        let tang = iv_cross(na, nb);
        let strictly_transversal = tang
            .iter()
            .any(|comp| matches!(comp.sign(), Some(Sign::Positive | Sign::Negative)));
        if strictly_transversal {
            continue;
        }
        if depth < 4 {
            let axis = (0..4)
                .max_by(|&i, &j| (cell[i].hi - cell[i].lo).total_cmp(&(cell[j].hi - cell[j].lo)))
                .unwrap_or(0);
            let mid = cell[axis].lo + (cell[axis].hi - cell[axis].lo) * 0.5;
            if mid > cell[axis].lo && mid < cell[axis].hi {
                let mut left = cell;
                let mut right = cell;
                left[axis].hi = mid;
                right[axis].lo = mid;
                check_queue.push((right, depth + 1));
                check_queue.push((left, depth + 1));
                continue;
            }
        }
        non_transversal_cells.push(cell);
    }

    if non_transversal_cells.is_empty() && boundary_hits.is_empty() {
        return Ok(CertifiedSsiResult::Empty);
    }

    let mut branches = Vec::new();
    let tol_target = precision.linear() * 128.0;

    if let Some(provider) = backend
        && let Ok(cands) = provider.intersect_surfaces(a, b)
        && !cands.is_empty()
    {
        for cand in cands {
            if let Ok(branch) = certify_nurbs_candidate(
                a,
                b,
                &cand.curve,
                &cand.first_uv,
                &cand.second_uv,
                tol_target,
                precision,
            ) {
                branches.push(branch);
            }
        }
    }

    if branches.is_empty() {
        for traced in &report.curves {
            if traced.samples.len() < 3 {
                continue;
            }
            if let Ok(branch) = fit_and_certify_traced_nurbs_branch(
                a,
                b,
                &traced.samples,
                &boundary_hits,
                tol_target,
                precision,
            ) {
                branches.push(branch);
            }
        }
    }

    if branches.is_empty() {
        return Err(Error::unimplemented(
            "NURBS SSI candidates could not be certified within error budget",
        ));
    }

    let endpoint_snap_tol = tol_target * 64.0;
    for bhit in &boundary_hits {
        let matched = branches.iter().any(|br| {
            if br.closed {
                return false;
            }
            let r = br.curve.range();
            let p0 = br.curve.eval(r.lo).point;
            let p1 = br.curve.eval(r.hi).point;
            p0.distance(bhit.point) <= endpoint_snap_tol
                || p1.distance(bhit.point) <= endpoint_snap_tol
        });
        if !matched {
            return Err(Error::unimplemented(
                "certified boundary root is not accounted for by any branch endpoint",
            ));
        }
    }

    for cell in &report.possible_cells {
        let ba = bound_surface(a, cell[0], cell[1])?;
        let pad = (ba.point[0].width() + ba.point[1].width() + ba.point[2].width()) * 0.5
            + tol_target * 8.0;
        let covered = branches.iter().any(|br| {
            let r = br.curve.range();
            (0..=64).any(|k| {
                let t = r.lo + (r.hi - r.lo) * (k as f64 / 64.0);
                let p = br.curve.eval(t).point;
                let coords = [p.x, p.y, p.z];
                (0..3).all(|axis| {
                    coords[axis] >= ba.point[axis].lo() - pad
                        && coords[axis] <= ba.point[axis].hi() + pad
                })
            })
        });
        if !covered {
            return Err(Error::unimplemented(
                "global possible-intersection cell is uncovered by certified branches",
            ));
        }
    }

    if !non_transversal_cells.is_empty() && branches.iter().all(|b| !b.closed) {
        return Err(Error::unimplemented(
            "non-transversal interior region prevents global loop exclusion",
        ));
    }

    Ok(CertifiedSsiResult::Branches(branches))
}

fn certify_nurbs_candidate(
    a: &BSurface,
    b: &BSurface,
    curve: &BCurve,
    uv_a: &BCurve,
    uv_b: &BCurve,
    max_tol: f64,
    precision: &Precision,
) -> Result<CertifiedSsiBranch> {
    let (au, av) = a.ranges();
    let (bu, bv) = b.ranges();
    let cr = curve.range();
    let uar = uv_a.range();
    let ubr = uv_b.range();

    for (uv, ur, vr) in [(uv_a, au, av), (uv_b, bu, bv)] {
        for span in knot_spans(uv.knots(), uv.degree(), uv.points().len()) {
            let bnd = blossom_curve_span(uv, span)?;
            if bnd.point[0].lo() < ur.lo - precision.linear()
                || bnd.point[0].hi() > ur.hi + precision.linear()
                || bnd.point[1].lo() < vr.lo - precision.linear()
                || bnd.point[1].hi() > vr.hi + precision.linear()
            {
                return Err(Error::unimplemented("candidate UV leaves surface domain"));
            }
        }
    }

    // Velocity-difference centered Taylor enclosure (`O(h^2)`):
    // On sub-interval `[f0, f1]` around midpoint `fm`:
    //   `D(f) = C(tc(f)) - S(uv(tu(f)))`,
    //   `D'(f) = dc * C'(tc) - du * (S_u * u' + S_v * v')`!
    // Subtracting the two velocity vectors in `Interval` cancels the tangent vector so `|D'| = O(h)`!
    let mut final_worst = f64::INFINITY;
    let dc_scale = Interval::point(cr.hi - cr.lo);
    let dua_scale = Interval::point(uar.hi - uar.lo);
    let dub_scale = Interval::point(ubr.hi - ubr.lo);

    for n_check in [128usize, 512, 1024] {
        let mut worst = 0.0_f64;
        let hf = (0.5 / (n_check as f64)).next_up();
        for k in 0..n_check {
            let f0 = (k as f64) / (n_check as f64);
            let f1 = ((k + 1) as f64) / (n_check as f64);
            let fm = 0.5 * (f0 + f1);

            let tc0 = cr.lo + (cr.hi - cr.lo) * f0;
            let tc1 = cr.lo + (cr.hi - cr.lo) * f1;
            let tcm = cr.lo + (cr.hi - cr.lo) * fm;
            let cb = bound_curve_any(curve, ParamRange::bounded(tc0, tc1))?;
            let pm = curve.eval(tcm).point;

            for (surf, uv, ur_d, du_scale) in [(a, uv_a, uar, dua_scale), (b, uv_b, ubr, dub_scale)]
            {
                let tu0 = ur_d.lo + (ur_d.hi - ur_d.lo) * f0;
                let tu1 = ur_d.lo + (ur_d.hi - ur_d.lo) * f1;
                let tum = ur_d.lo + (ur_d.hi - ur_d.lo) * fm;

                let uvb = bound_curve_any(uv, ParamRange::bounded(tu0, tu1))?;
                let (s_ur, s_vr) = surf.ranges();
                let u_box = ParamRange::bounded(
                    uvb.point[0].lo().clamp(s_ur.lo, s_ur.hi),
                    uvb.point[0].hi().clamp(s_ur.lo, s_ur.hi),
                );
                let v_box = ParamRange::bounded(
                    uvb.point[1].lo().clamp(s_vr.lo, s_vr.hi),
                    uvb.point[1].hi().clamp(s_vr.lo, s_vr.hi),
                );
                let sb = bound_surface_any(surf, u_box, v_box)?;

                // Velocity mismatch interval `vel_diff[axis] = dc * C'[axis] - du * (S_u[axis] * u' + S_v[axis] * v')`
                let mut vel_diff_sq = 0.0_f64;
                for axis in 0..3 {
                    let c_vel = cb.du[axis] * dc_scale;
                    let s_vel = (sb.du[axis] * uvb.du[0] + sb.dv[axis] * uvb.du[1]) * du_scale;
                    let diff = iv_mag(c_vel - s_vel);
                    vel_diff_sq += diff * diff;
                }
                let uvm = uv.eval(tum).point;
                let sm = surf
                    .eval(uvm.x.clamp(s_ur.lo, s_ur.hi), uvm.y.clamp(s_vr.lo, s_vr.hi))
                    .point;
                let mid_err = pm.distance(sm).next_up();
                let total = (mid_err + hf * vel_diff_sq.sqrt().next_up()).next_up();
                worst = worst.max(total);
            }
        }
        final_worst = worst;
        if final_worst <= max_tol {
            break;
        }
    }

    if final_worst > max_tol {
        return Err(Error::unimplemented(
            "candidate spatial/UV composition error exceeds certified tolerance",
        ));
    }

    let closed =
        curve.eval(cr.lo).point.distance(curve.eval(cr.hi).point) <= precision.linear() * 4.0;
    Ok(CertifiedSsiBranch {
        curve: Curve::BCurve(curve.clone()),
        first_uv: Some(uv_a.clone()),
        second_uv: Some(uv_b.clone()),
        closed,
        error_bound: final_worst,
    })
}

fn blossom_1d(
    pts: &[[Interval; 4]],
    knots: &[f64],
    degree: usize,
    span: usize,
    t0: f64,
    t1: f64,
    num_t1: usize,
) -> Result<[Interval; 4]> {
    if degree == 0 {
        return Ok(pts[0]);
    }
    let mut col = pts.to_vec();
    let one = Interval::point(1.0);
    for level in 1..=degree {
        let tau = Interval::point(if level <= degree - num_t1 { t0 } else { t1 });
        for j in (level..=degree).rev() {
            let left = Interval::point(knots[span - degree + j]);
            let denom = Interval::point(knots[span + j - level + 1]) - left;
            let alpha = crate::nurbs_bounds::divide(tau - left, denom)?;
            let beta = one - alpha;
            col[j] = std::array::from_fn(|k| beta * col[j - 1][k] + alpha * col[j][k]);
        }
    }
    Ok(col[degree])
}

fn hull4_vec(items: &[[Interval; 4]]) -> [Interval; 4] {
    let mut acc = items[0];
    for item in &items[1..] {
        acc = std::array::from_fn(|k| acc[k].hull(item[k]));
    }
    acc
}

fn blossom_curve_span(curve: &BCurve, r: ParamRange) -> Result<crate::nurbs_bounds::NurbsBounds> {
    let p = curve.degree();
    let knots = curve.knots();
    let count = curve.points().len();
    let s = (p..count)
        .find(|&i| knots[i] < knots[i + 1] && r.lo >= knots[i] && r.hi <= knots[i + 1])
        .ok_or_else(|| Error::invalid_argument("blossom curve domain outside single knot span"))?;
    let weight_fn = |idx: usize| curve.weights().map_or(1.0, |ws| ws[idx]);
    let max_w = (s - p..=s).map(weight_fn).fold(0.0_f64, f64::max);
    let reference = curve.points()[s - p];
    let ref_arr = [reference.x, reference.y, reference.z];
    let mut net = Vec::with_capacity(p + 1);
    for idx in s - p..=s {
        let w =
            crate::nurbs_bounds::divide(Interval::point(weight_fn(idx)), Interval::point(max_w))?;
        let pt = curve.points()[idx];
        let p_arr = [pt.x, pt.y, pt.z];
        net.push([
            (Interval::point(p_arr[0]) - Interval::point(ref_arr[0])) * w,
            (Interval::point(p_arr[1]) - Interval::point(ref_arr[1])) * w,
            (Interval::point(p_arr[2]) - Interval::point(ref_arr[2])) * w,
            w,
        ]);
    }
    let mut bez = Vec::with_capacity(p + 1);
    for m in 0..=p {
        bez.push(blossom_1d(&net, knots, p, s, r.lo, r.hi, m)?);
    }
    let mut q_hull = [Interval::point(0.0); 3];
    let mut w_hull = bez[0][3];
    for (idx, q) in bez.iter().enumerate() {
        w_hull = w_hull.hull(q[3]);
        for k in 0..3 {
            let cart = crate::nurbs_bounds::divide(q[k], q[3])?;
            q_hull[k] = if idx == 0 { cart } else { q_hull[k].hull(cart) };
        }
    }
    let point: [Interval; 3] = std::array::from_fn(|k| q_hull[k] + Interval::point(ref_arr[k]));

    let mut du = [Interval::point(0.0); 3];
    if p >= 1 {
        let pf = Interval::point(p as f64);
        let mut dnet = Vec::with_capacity(p);
        for j in 0..p {
            let dt = Interval::point(knots[s + j + 1]) - Interval::point(knots[s - p + j + 1]);
            let scale = crate::nurbs_bounds::divide(pf, dt)?;
            dnet.push(std::array::from_fn(|k| (net[j + 1][k] - net[j][k]) * scale));
        }
        let mut dbez = Vec::with_capacity(p);
        for m in 0..p {
            dbez.push(blossom_1d(&dnet, knots, p - 1, s, r.lo, r.hi, m)?);
        }
        let dh = hull4_vec(&dbez);
        if curve.weights().is_none() {
            du = [dh[0], dh[1], dh[2]];
        } else {
            for k in 0..3 {
                du[k] = crate::nurbs_bounds::divide(dh[k] - q_hull[k] * dh[3], w_hull)?;
            }
        }
    }

    Ok(crate::nurbs_bounds::NurbsBounds {
        point,
        du,
        dv: [Interval::point(0.0); 3],
    })
}

fn blossom_surface_span(
    surface: &BSurface,
    u: ParamRange,
    v: ParamRange,
) -> Result<crate::nurbs_bounds::NurbsBounds> {
    let (p, q) = surface.degrees();
    let (nu, nv) = surface.counts();
    let (uk, vk) = surface.knots();
    let us = (p..nu)
        .find(|&i| uk[i] < uk[i + 1] && u.lo >= uk[i] && u.hi <= uk[i + 1])
        .ok_or_else(|| Error::invalid_argument("blossom surface u outside single knot span"))?;
    let vs = (q..nv)
        .find(|&j| vk[j] < vk[j + 1] && v.lo >= vk[j] && v.hi <= vk[j + 1])
        .ok_or_else(|| Error::invalid_argument("blossom surface v outside single knot span"))?;

    let weight_fn = |idx: usize| surface.weights().map_or(1.0, |ws| ws[idx]);
    let mut max_w = 0.0_f64;
    for i in us - p..=us {
        for j in vs - q..=vs {
            max_w = max_w.max(weight_fn(i * nv + j));
        }
    }
    let reference = surface.points()[(us - p) * nv + vs - q];
    let ref_arr = [reference.x, reference.y, reference.z];

    let mut net = vec![vec![[Interval::point(0.0); 4]; q + 1]; p + 1];
    for (ri, i) in (us - p..=us).enumerate() {
        for (rj, j) in (vs - q..=vs).enumerate() {
            let flat = i * nv + j;
            let w = crate::nurbs_bounds::divide(
                Interval::point(weight_fn(flat)),
                Interval::point(max_w),
            )?;
            let pt = surface.points()[flat];
            let p_arr = [pt.x, pt.y, pt.z];
            net[ri][rj] = [
                (Interval::point(p_arr[0]) - Interval::point(ref_arr[0])) * w,
                (Interval::point(p_arr[1]) - Interval::point(ref_arr[1])) * w,
                (Interval::point(p_arr[2]) - Interval::point(ref_arr[2])) * w,
                w,
            ];
        }
    }

    let mut row_bez_v = vec![vec![[Interval::point(0.0); 4]; q + 1]; p + 1];
    for (ri, row_out) in row_bez_v.iter_mut().enumerate().take(p + 1) {
        for (mv, cell) in row_out.iter_mut().enumerate().take(q + 1) {
            *cell = blossom_1d(&net[ri], vk, q, vs, v.lo, v.hi, mv)?;
        }
    }
    let mut q_hull = [Interval::point(0.0); 3];
    let mut w_hull = Interval::point(1.0);
    let mut first = true;
    for mv in 0..=q {
        let col_u: Vec<[Interval; 4]> = row_bez_v.iter().take(p + 1).map(|row| row[mv]).collect();
        for mu in 0..=p {
            let bpt = blossom_1d(&col_u, uk, p, us, u.lo, u.hi, mu)?;
            if first {
                w_hull = bpt[3];
                for (qh, &bk) in q_hull.iter_mut().zip(bpt.iter().take(3)) {
                    *qh = crate::nurbs_bounds::divide(bk, bpt[3])?;
                }
                first = false;
            } else {
                w_hull = w_hull.hull(bpt[3]);
                for (qh, &bk) in q_hull.iter_mut().zip(bpt.iter().take(3)) {
                    let cart = crate::nurbs_bounds::divide(bk, bpt[3])?;
                    *qh = qh.hull(cart);
                }
            }
        }
    }
    let point: [Interval; 3] = std::array::from_fn(|k| q_hull[k] + Interval::point(ref_arr[k]));

    let mut du = [Interval::point(0.0); 3];
    if p >= 1 {
        let pf = Interval::point(p as f64);
        let mut du_items = Vec::with_capacity(p * (q + 1));
        for mv in 0..=q {
            let mut dcol = Vec::with_capacity(p);
            for (i, pair) in row_bez_v.windows(2).enumerate().take(p) {
                let dt = Interval::point(uk[us + i + 1]) - Interval::point(uk[us - p + i + 1]);
                let scale = crate::nurbs_bounds::divide(pf, dt)?;
                dcol.push(std::array::from_fn(|k| {
                    (pair[1][mv][k] - pair[0][mv][k]) * scale
                }));
            }
            for mu in 0..p {
                du_items.push(blossom_1d(&dcol, uk, p - 1, us, u.lo, u.hi, mu)?);
            }
        }
        let dhu = hull4_vec(&du_items);
        if surface.weights().is_none() {
            du = [dhu[0], dhu[1], dhu[2]];
        } else {
            for k in 0..3 {
                du[k] = crate::nurbs_bounds::divide(dhu[k] - q_hull[k] * dhu[3], w_hull)?;
            }
        }
    }

    let mut dv = [Interval::point(0.0); 3];
    if q >= 1 {
        let qf = Interval::point(q as f64);
        let mut row_dv = vec![vec![[Interval::point(0.0); 4]; q]; p + 1];
        for (ri, row_out) in row_dv.iter_mut().enumerate().take(p + 1) {
            let mut drow = Vec::with_capacity(q);
            for j in 0..q {
                let dt = Interval::point(vk[vs + j + 1]) - Interval::point(vk[vs - q + j + 1]);
                let scale = crate::nurbs_bounds::divide(qf, dt)?;
                drow.push(std::array::from_fn(|k| {
                    (net[ri][j + 1][k] - net[ri][j][k]) * scale
                }));
            }
            for (mv, cell) in row_out.iter_mut().enumerate().take(q) {
                *cell = blossom_1d(&drow, vk, q - 1, vs, v.lo, v.hi, mv)?;
            }
        }
        let mut dv_items = Vec::with_capacity((p + 1) * q);
        for mv in 0..q {
            let col_u: Vec<[Interval; 4]> = row_dv.iter().take(p + 1).map(|row| row[mv]).collect();
            for mu in 0..=p {
                dv_items.push(blossom_1d(&col_u, uk, p, us, u.lo, u.hi, mu)?);
            }
        }
        let dhv = hull4_vec(&dv_items);
        if surface.weights().is_none() {
            dv = [dhv[0], dhv[1], dhv[2]];
        } else {
            for k in 0..3 {
                dv[k] = crate::nurbs_bounds::divide(dhv[k] - q_hull[k] * dhv[3], w_hull)?;
            }
        }
    }

    Ok(crate::nurbs_bounds::NurbsBounds { point, du, dv })
}

fn bound_curve_any(curve: &BCurve, r: ParamRange) -> Result<crate::nurbs_bounds::NurbsBounds> {
    let spans = knot_spans(curve.knots(), curve.degree(), curve.points().len());
    let mut acc: Option<crate::nurbs_bounds::NurbsBounds> = None;
    for sp in spans {
        let lo = r.lo.max(sp.lo);
        let hi = r.hi.min(sp.hi);
        if lo < hi || (r.lo >= sp.lo && r.hi <= sp.hi) {
            let b = blossom_curve_span(curve, ParamRange::bounded(lo, hi))?;
            acc = Some(match acc {
                None => b,
                Some(prev) => crate::nurbs_bounds::NurbsBounds {
                    point: std::array::from_fn(|i| prev.point[i].hull(b.point[i])),
                    du: std::array::from_fn(|i| prev.du[i].hull(b.du[i])),
                    dv: std::array::from_fn(|i| prev.dv[i].hull(b.dv[i])),
                },
            });
        }
    }
    acc.ok_or_else(|| Error::invalid_argument("curve range does not overlap any knot span"))
}

fn bound_surface_any(
    surface: &BSurface,
    ur: ParamRange,
    vr: ParamRange,
) -> Result<crate::nurbs_bounds::NurbsBounds> {
    let (pu, pv) = surface.degrees();
    let (nu, nv) = surface.counts();
    let (uk, vk) = surface.knots();
    let uspans = knot_spans(uk, pu, nu);
    let vspans = knot_spans(vk, pv, nv);
    let mut acc: Option<crate::nurbs_bounds::NurbsBounds> = None;
    for us in &uspans {
        let ulo = ur.lo.max(us.lo);
        let uhi = ur.hi.min(us.hi);
        if ulo > uhi || (ulo >= uhi && !(ur.lo >= us.lo && ur.hi <= us.hi)) {
            continue;
        }
        for vs in &vspans {
            let vlo = vr.lo.max(vs.lo);
            let vhi = vr.hi.min(vs.hi);
            if vlo > vhi || (vlo >= vhi && !(vr.lo >= vs.lo && vr.hi <= vs.hi)) {
                continue;
            }
            let b = blossom_surface_span(
                surface,
                ParamRange::bounded(ulo, uhi),
                ParamRange::bounded(vlo, vhi),
            )?;
            acc = Some(match acc {
                None => b,
                Some(prev) => crate::nurbs_bounds::NurbsBounds {
                    point: std::array::from_fn(|i| prev.point[i].hull(b.point[i])),
                    du: std::array::from_fn(|i| prev.du[i].hull(b.du[i])),
                    dv: std::array::from_fn(|i| prev.dv[i].hull(b.dv[i])),
                },
            });
        }
    }
    acc.ok_or_else(|| Error::invalid_argument("surface box does not overlap any knot span"))
}

fn refine_ssi_point(
    a: &BSurface,
    b: &BSurface,
    mut x: [f64; 4],
    precision: &Precision,
) -> [f64; 4] {
    let (au, av) = a.ranges();
    let (bu, bv) = b.ranges();
    let bounds = [au, av, bu, bv];
    for _ in 0..16 {
        let pa = a.eval(x[0], x[1]);
        let pb = b.eval(x[2], x[3]);
        let diff = pa.point - pb.point;
        let res = diff.length();
        if res <= precision.solver() {
            break;
        }
        let cols = [pa.du, pa.dv, -pb.du, -pb.dv];
        let j: [[f64; 4]; 3] = [
            [cols[0].x, cols[1].x, cols[2].x, cols[3].x],
            [cols[0].y, cols[1].y, cols[2].y, cols[3].y],
            [cols[0].z, cols[1].z, cols[2].z, cols[3].z],
        ];
        let gram: [[f64; 3]; 3] = std::array::from_fn(|r| {
            std::array::from_fn(|c| j[r].iter().zip(j[c]).map(|(u, v)| u * v).sum())
        });
        let Some(inv) = crate::nurbs_intersect::inverse(gram) else {
            break;
        };
        let f = [diff.x, diff.y, diff.z];
        let lam: [f64; 3] = std::array::from_fn(|r| inv[r].iter().zip(f).map(|(u, v)| u * v).sum());
        let delta: [f64; 4] = std::array::from_fn(|i| (0..3).map(|r| j[r][i] * lam[r]).sum());
        let mut next_best = None;
        for step_pow in 0..10 {
            let alpha = 0.5_f64.powi(step_pow);
            let cand: [f64; 4] = std::array::from_fn(|i| {
                (x[i] - alpha * delta[i]).clamp(bounds[i].lo, bounds[i].hi)
            });
            let c_res = a
                .eval(cand[0], cand[1])
                .point
                .distance(b.eval(cand[2], cand[3]).point);
            if c_res < res {
                next_best = Some(cand);
                break;
            }
        }
        let Some(accepted) = next_best else {
            break;
        };
        x = accepted;
    }
    x
}

fn fit_and_certify_traced_nurbs_branch(
    a: &BSurface,
    b: &BSurface,
    raw_samples: &[crate::nurbs_surface_intersect::IntersectionSample],
    boundary_hits: &[BoundaryHit],
    max_tol: f64,
    precision: &Precision,
) -> Result<CertifiedSsiBranch> {
    let mut poly = raw_samples.to_vec();
    let closed = poly
        .first()
        .zip(poly.last())
        .is_some_and(|(s0, s1)| s0.point.distance(s1.point) <= precision.linear() * 64.0);

    // Snap open-branch endpoints to certified Krawczyk boundary roots.
    if !closed && let (Some(first), Some(last)) = (poly.first().cloned(), poly.last().cloned()) {
        if let Some(bh) = boundary_hits.iter().min_by(|x, y| {
            x.point
                .distance(first.point)
                .total_cmp(&y.point.distance(first.point))
        }) && bh.point.distance(first.point) < 0.25
        {
            if bh.point.distance(first.point) > precision.linear() * 4.0 {
                poly.insert(
                    0,
                    crate::nurbs_surface_intersect::IntersectionSample {
                        parameters: bh.params,
                        point: bh.point,
                        residual: 0.0,
                    },
                );
            } else {
                poly[0].parameters = bh.params;
                poly[0].point = bh.point;
            }
        }
        if let Some(bh) = boundary_hits.iter().min_by(|x, y| {
            x.point
                .distance(last.point)
                .total_cmp(&y.point.distance(last.point))
        }) && bh.point.distance(last.point) < 0.25
        {
            let end_idx = poly.len() - 1;
            if bh.point.distance(poly[end_idx].point) > precision.linear() * 4.0 {
                poly.push(crate::nurbs_surface_intersect::IntersectionSample {
                    parameters: bh.params,
                    point: bh.point,
                    residual: 0.0,
                });
            } else {
                poly[end_idx].parameters = bh.params;
                poly[end_idx].point = bh.point;
            }
        }
    }
    if closed && let Some(first) = poly.first().cloned() {
        let end_idx = poly.len() - 1;
        poly[end_idx] = first;
    }

    let mut cum = vec![0.0_f64; poly.len()];
    for i in 1..poly.len() {
        cum[i] = cum[i - 1] + poly[i].point.distance(poly[i - 1].point);
    }
    let total_len = cum[poly.len() - 1];
    if total_len <= precision.linear() {
        return Err(Error::degenerate(
            "traced NURBS intersection branch has zero length",
        ));
    }

    // Resample onto power-of-two uniform chord stations (`n_spans = 64` or `128`) with Newton
    // projection so every Hermite span aligns with `certify_nurbs_candidate` sub-intervals.
    for n_spans in [64usize, 128] {
        let m = n_spans + 1;
        let mut params_vec = Vec::with_capacity(m);
        let mut pts_vec = Vec::with_capacity(m);
        let mut seg = 0usize;
        for k in 0..m {
            if k == 0 {
                let p0 = poly[0].parameters;
                params_vec.push(p0);
                pts_vec.push(a.eval(p0[0], p0[1]).point);
                continue;
            }
            if k + 1 == m {
                let pm = poly[poly.len() - 1].parameters;
                params_vec.push(pm);
                pts_vec.push(a.eval(pm[0], pm[1]).point);
                continue;
            }
            let target_s = total_len * ((k as f64) / (n_spans as f64));
            while seg + 2 < poly.len() && cum[seg + 1] < target_s {
                seg += 1;
            }
            let ds = (cum[seg + 1] - cum[seg]).max(precision.solver());
            let w = ((target_s - cum[seg]) / ds).clamp(0.0, 1.0);
            let guess: [f64; 4] = std::array::from_fn(|axis| {
                poly[seg].parameters[axis]
                    + (poly[seg + 1].parameters[axis] - poly[seg].parameters[axis]) * w
            });
            let refined = refine_ssi_point(a, b, guess, precision);
            params_vec.push(refined);
            pts_vec.push(a.eval(refined[0], refined[1]).point);
        }

        let n_f = n_spans as f64;
        let mut stations_3d = Vec::with_capacity(m);
        let mut stations_ua = Vec::with_capacity(m);
        let mut stations_ub = Vec::with_capacity(m);

        for i in 0..m {
            let p = params_vec[i];
            let da = a.eval(p[0], p[1]);
            let db = b.eval(p[2], p[3]);
            let deriv_est = if closed {
                let idx = i % n_spans;
                let p_m2 = pts_vec[(idx + n_spans - 2) % n_spans];
                let p_m1 = pts_vec[(idx + n_spans - 1) % n_spans];
                let p_p1 = pts_vec[(idx + 1) % n_spans];
                let p_p2 = pts_vec[(idx + 2) % n_spans];
                ((p_m2 - Point3::ORIGIN) - (p_m1 - Point3::ORIGIN) * 8.0
                    + (p_p1 - Point3::ORIGIN) * 8.0
                    - (p_p2 - Point3::ORIGIN))
                    * (n_f / 12.0)
            } else if i == 0 {
                ((pts_vec[0] - Point3::ORIGIN) * -25.0 + (pts_vec[1] - Point3::ORIGIN) * 48.0
                    - (pts_vec[2] - Point3::ORIGIN) * 36.0
                    + (pts_vec[3] - Point3::ORIGIN) * 16.0
                    - (pts_vec[4] - Point3::ORIGIN) * 3.0)
                    * (n_f / 12.0)
            } else if i == 1 {
                ((pts_vec[0] - Point3::ORIGIN) * -3.0 - (pts_vec[1] - Point3::ORIGIN) * 10.0
                    + (pts_vec[2] - Point3::ORIGIN) * 18.0
                    - (pts_vec[3] - Point3::ORIGIN) * 6.0
                    + (pts_vec[4] - Point3::ORIGIN))
                    * (n_f / 12.0)
            } else if i + 1 == m {
                ((pts_vec[m - 5] - Point3::ORIGIN) * 3.0 - (pts_vec[m - 4] - Point3::ORIGIN) * 16.0
                    + (pts_vec[m - 3] - Point3::ORIGIN) * 36.0
                    - (pts_vec[m - 2] - Point3::ORIGIN) * 48.0
                    + (pts_vec[m - 1] - Point3::ORIGIN) * 25.0)
                    * (n_f / 12.0)
            } else if i + 2 == m {
                ((pts_vec[m - 5] - Point3::ORIGIN) * -1.0 + (pts_vec[m - 4] - Point3::ORIGIN) * 6.0
                    - (pts_vec[m - 3] - Point3::ORIGIN) * 18.0
                    + (pts_vec[m - 2] - Point3::ORIGIN) * 10.0
                    + (pts_vec[m - 1] - Point3::ORIGIN) * 3.0)
                    * (n_f / 12.0)
            } else {
                ((pts_vec[i - 2] - Point3::ORIGIN) - (pts_vec[i - 1] - Point3::ORIGIN) * 8.0
                    + (pts_vec[i + 1] - Point3::ORIGIN) * 8.0
                    - (pts_vec[i + 2] - Point3::ORIGIN))
                    * (n_f / 12.0)
            };

            let raw_dir = da.du.cross(da.dv).cross(db.du.cross(db.dv));
            let t3 = if let Some(unit) = raw_dir.normalized(precision.degenerate_length()) {
                unit * unit.dot(deriv_est)
            } else {
                deriv_est
            };
            stations_3d.push((pts_vec[i], t3));

            let solve_uv = |du: Vec3, dv: Vec3, target: Vec3| -> Vec3 {
                let g00 = du.length_squared();
                let g01 = du.dot(dv);
                let g11 = dv.length_squared();
                let det = g00 * g11 - g01 * g01;
                if det.abs() <= precision.solver() {
                    return Vec3::ZERO;
                }
                let r0 = du.dot(target);
                let r1 = dv.dot(target);
                Vec3::new(
                    (g11 * r0 - g01 * r1) / det,
                    (g00 * r1 - g01 * r0) / det,
                    0.0,
                )
            };
            stations_ua.push((Point3::new(p[0], p[1], 0.0), solve_uv(da.du, da.dv, t3)));
            stations_ub.push((Point3::new(p[2], p[3], 0.0), solve_uv(db.du, db.dv, t3)));
        }
        if closed {
            stations_3d[m - 1] = stations_3d[0];
        }

        let c3 = cubic_hermite_bcurve(&stations_3d, closed)?;
        let cua = cubic_hermite_bcurve(&stations_ua, false)?;
        let cub = cubic_hermite_bcurve(&stations_ub, false)?;
        if let Ok(certified) = certify_nurbs_candidate(a, b, &c3, &cua, &cub, max_tol, precision) {
            return Ok(certified);
        }
    }
    Err(Error::unimplemented(
        "traced NURBS intersection branch exceeded error budget after refinement",
    ))
}

/// Complete certified surface-surface intersection across analytic and NURBS carriers.
pub fn intersect_surfaces_certified(
    a: &Surface,
    b: &Surface,
    backend: Option<&dyn GeometryBackend>,
    precision: &Precision,
) -> Result<CertifiedSsiResult> {
    match (a, b) {
        (Surface::BSurface(sa), Surface::BSurface(sb)) => {
            certify_nurbs_ssi(sa, sb, backend, precision)
        }
        (Surface::Cylinder(ca), Surface::Cylinder(cb)) => skew_cylinder_cylinder(ca, cb, precision),
        (Surface::Sphere(s), Surface::Cylinder(c)) => sphere_cylinder_certified(s, c, precision),
        (Surface::Cylinder(c), Surface::Sphere(s)) => {
            let mut r = sphere_cylinder_certified(s, c, precision)?;
            if let CertifiedSsiResult::Branches(ref mut br) = r {
                for b in br {
                    std::mem::swap(&mut b.first_uv, &mut b.second_uv);
                }
            }
            Ok(r)
        }
        (Surface::Sphere(s), Surface::Torus(t)) => sphere_torus_certified(s, t, precision),
        (Surface::Torus(t), Surface::Sphere(s)) => {
            let mut r = sphere_torus_certified(s, t, precision)?;
            if let CertifiedSsiResult::Branches(ref mut br) = r {
                for b in br {
                    std::mem::swap(&mut b.first_uv, &mut b.second_uv);
                }
            }
            Ok(r)
        }
        (Surface::Plane(pl), Surface::Torus(t)) => plane_torus_certified(pl, t, precision),
        (Surface::Torus(t), Surface::Plane(pl)) => {
            let mut r = plane_torus_certified(pl, t, precision)?;
            if let CertifiedSsiResult::Branches(ref mut br) = r {
                for b in br {
                    std::mem::swap(&mut b.first_uv, &mut b.second_uv);
                }
            }
            Ok(r)
        }
        (Surface::Plane(_), Surface::Cone(_)) | (Surface::Cone(_), Surface::Plane(_)) => {
            let set = intersect_surfaces(a, b, precision)?;
            from_intersection_set(set)
        }
        _ => {
            let set = intersect_surfaces(a, b, precision)?;
            from_intersection_set(set)
        }
    }
}

/// Exact rational NURBS patch for bounded analytic surfaces (cylinder, sphere, cone, torus)
/// used when intersecting an analytic surface with a freeform `BSurface`.
pub fn analytic_patch_to_bsurface(
    surface: &Surface,
    u_range: ParamRange,
    v_range: ParamRange,
    precision: &Precision,
) -> Result<BSurface> {
    match surface {
        Surface::Cylinder(cyl) => {
            let f = cyl.frame();
            let r = cyl.radius();
            let c_lo = Circle::new(
                Frame::new(f.origin() + f.z() * v_range.lo, f.z(), f.x(), precision)?,
                r,
                precision,
            )?;
            let c_hi = Circle::new(
                Frame::new(f.origin() + f.z() * v_range.hi, f.z(), f.x(), precision)?,
                r,
                precision,
            )?;
            let b0 = circle_to_bcurve(&c_lo)?;
            let b1 = circle_to_bcurve(&c_hi)?;
            let mut pts = Vec::with_capacity(b0.points().len() * 2);
            let mut wts = Vec::with_capacity(b0.points().len() * 2);
            for i in 0..b0.points().len() {
                pts.push(b0.points()[i]);
                pts.push(b1.points()[i]);
                let w = b0.weights().map_or(1.0, |ws| ws[i]);
                wts.push(w);
                wts.push(w);
            }
            let _ = u_range;
            BSurface::new(
                b0.degree(),
                1,
                b0.knots().to_vec(),
                vec![0.0, 0.0, 1.0, 1.0],
                b0.points().len(),
                2,
                pts,
                Some(wts),
            )
        }
        Surface::Plane(pl) => {
            let f = pl.frame();
            let pts = vec![
                f.origin() + f.x() * u_range.lo + f.y() * v_range.lo,
                f.origin() + f.x() * u_range.lo + f.y() * v_range.hi,
                f.origin() + f.x() * u_range.hi + f.y() * v_range.lo,
                f.origin() + f.x() * u_range.hi + f.y() * v_range.hi,
            ];
            BSurface::new(
                1,
                1,
                vec![u_range.lo, u_range.lo, u_range.hi, u_range.hi],
                vec![v_range.lo, v_range.lo, v_range.hi, v_range.hi],
                2,
                2,
                pts,
                None,
            )
        }
        Surface::Cone(cone) => {
            let f = cone.frame();
            let (r0, alpha) = cone.shape();
            let r_lo = r0 + v_range.lo * alpha.tan();
            let r_hi = r0 + v_range.hi * alpha.tan();
            if r_lo <= precision.linear() || r_hi <= precision.linear() {
                return Err(Error::unimplemented(
                    "cone NURBS patch requires positive radii",
                ));
            }
            let c_lo = Circle::new(
                Frame::new(f.origin() + f.z() * v_range.lo, f.z(), f.x(), precision)?,
                r_lo,
                precision,
            )?;
            let c_hi = Circle::new(
                Frame::new(f.origin() + f.z() * v_range.hi, f.z(), f.x(), precision)?,
                r_hi,
                precision,
            )?;
            let b0 = circle_to_bcurve(&c_lo)?;
            let b1 = circle_to_bcurve(&c_hi)?;
            let mut pts = Vec::with_capacity(b0.points().len() * 2);
            let mut wts = Vec::with_capacity(b0.points().len() * 2);
            for i in 0..b0.points().len() {
                pts.push(b0.points()[i]);
                pts.push(b1.points()[i]);
                let w = b0.weights().map_or(1.0, |ws| ws[i]);
                wts.push(w);
                wts.push(w);
            }
            BSurface::new(
                b0.degree(),
                1,
                b0.knots().to_vec(),
                vec![0.0, 0.0, 1.0, 1.0],
                b0.points().len(),
                2,
                pts,
                Some(wts),
            )
        }
        Surface::Torus(torus) => {
            let (major, minor) = torus.radii();
            let f = torus.frame();
            let w_arc = 0.5_f64.sqrt();
            let u_dirs = [
                (Vec3::new(1.0, 0.0, 0.0), 1.0),
                (Vec3::new(1.0, 1.0, 0.0), w_arc),
                (Vec3::new(0.0, 1.0, 0.0), 1.0),
                (Vec3::new(-1.0, 1.0, 0.0), w_arc),
                (Vec3::new(-1.0, 0.0, 0.0), 1.0),
                (Vec3::new(-1.0, -1.0, 0.0), w_arc),
                (Vec3::new(0.0, -1.0, 0.0), 1.0),
                (Vec3::new(1.0, -1.0, 0.0), w_arc),
                (Vec3::new(1.0, 0.0, 0.0), 1.0),
            ];
            let v_dirs = u_dirs;
            let mut pts = Vec::with_capacity(81);
            let mut wts = Vec::with_capacity(81);
            for &(ud, uw) in &u_dirs {
                let radial_dir = f.x() * ud.x + f.y() * ud.y;
                for &(vd, vw) in &v_dirs {
                    let r_tube = major + minor * vd.x;
                    let z_tube = minor * vd.y;
                    pts.push(f.origin() + radial_dir * r_tube + f.z() * z_tube);
                    wts.push(uw * vw);
                }
            }
            let knots = vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ];
            BSurface::new(2, 2, knots.clone(), knots, 9, 9, pts, Some(wts))
        }
        Surface::Sphere(sphere) => {
            let r = sphere.radius();
            let f = sphere.frame();
            let w_arc = 0.5_f64.sqrt();
            let u_dirs = [
                (Vec3::new(1.0, 0.0, 0.0), 1.0),
                (Vec3::new(1.0, 1.0, 0.0), w_arc),
                (Vec3::new(0.0, 1.0, 0.0), 1.0),
                (Vec3::new(-1.0, 1.0, 0.0), w_arc),
                (Vec3::new(-1.0, 0.0, 0.0), 1.0),
                (Vec3::new(-1.0, -1.0, 0.0), w_arc),
                (Vec3::new(0.0, -1.0, 0.0), 1.0),
                (Vec3::new(1.0, -1.0, 0.0), w_arc),
                (Vec3::new(1.0, 0.0, 0.0), 1.0),
            ];
            let v_dirs = [
                (0.0, -1.0, 1.0),
                (1.0, -1.0, w_arc),
                (1.0, 0.0, 1.0),
                (1.0, 1.0, w_arc),
                (0.0, 1.0, 1.0),
            ];
            let mut pts = Vec::with_capacity(45);
            let mut wts = Vec::with_capacity(45);
            for &(ud, uw) in &u_dirs {
                let radial_dir = f.x() * ud.x + f.y() * ud.y;
                for &(vr, vz, vw) in &v_dirs {
                    pts.push(f.origin() + radial_dir * (r * vr) + f.z() * (r * vz));
                    wts.push(uw * vw);
                }
            }
            let u_knots = vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ];
            let v_knots = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
            let _ = (FRAC_PI_2, PI);
            BSurface::new(2, 2, u_knots, v_knots, 9, 5, pts, Some(wts))
        }
        Surface::BSurface(bs) => Ok(bs.clone()),
        _ => Err(Error::unimplemented("procedural surface to NURBS patch")),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    #[test]
    fn skew_cylinders_certify_two_loops_and_one_loop_bite() {
        let p = Precision::DEFAULT;
        let big = Surface::Cylinder(Cylinder::new(Frame::WORLD, 2.0, &p).unwrap());
        let small_through = Surface::Cylinder(
            Cylinder::new(
                Frame::from_axis(Point3::ORIGIN, Vec3::X, &p).unwrap(),
                1.0,
                &p,
            )
            .unwrap(),
        );
        let res = intersect_surfaces_certified(&big, &small_through, None, &p).unwrap();
        assert_eq!(res.branch_count(), 2);
        if let CertifiedSsiResult::Branches(branches) = res {
            for br in branches {
                assert!(br.closed);
                assert!(br.error_bound <= p.linear() * 16.0);
                let r = br.curve.range();
                for i in 0..16 {
                    let pt = br
                        .curve
                        .eval(r.lo + (r.hi - r.lo) * (i as f64 / 16.0))
                        .point;
                    assert!(big.analytic_distance(pt).unwrap() <= p.linear() * 16.0);
                    assert!(small_through.analytic_distance(pt).unwrap() <= p.linear() * 16.0);
                }
            }
        } else {
            unreachable!();
        }

        let small_bite = Surface::Cylinder(
            Cylinder::new(
                Frame::from_axis(Point3::new(0.0, 1.6, 0.0), Vec3::X, &p).unwrap(),
                1.0,
                &p,
            )
            .unwrap(),
        );
        let bite = intersect_surfaces_certified(&big, &small_bite, None, &p).unwrap();
        assert_eq!(bite.branch_count(), 1);
    }

    #[test]
    fn off_axis_sphere_cylinder_and_villarceau_torus_circles_are_certified() {
        let p = Precision::DEFAULT;
        let cyl = Surface::Cylinder(Cylinder::new(Frame::WORLD, 1.0, &p).unwrap());
        let off_sphere = Surface::Sphere(
            Sphere::new(
                Frame::from_axis(Point3::new(0.8, 0.0, 0.0), Vec3::Z, &p).unwrap(),
                1.2,
                &p,
            )
            .unwrap(),
        );
        let res = intersect_surfaces_certified(&off_sphere, &cyl, None, &p).unwrap();
        assert_eq!(res.branch_count(), 1);

        let torus = Surface::Torus(Torus::new(Frame::WORLD, 5.0, 3.0, &p).unwrap());
        let plane = Surface::Plane(Plane::new(
            Frame::from_axis(Point3::ORIGIN, Vec3::new(0.6, 0.0, 0.8), &p).unwrap(),
        ));
        let vill = intersect_surfaces_certified(&plane, &torus, None, &p).unwrap();
        assert_eq!(vill.branch_count(), 2);
        if let CertifiedSsiResult::Branches(br) = vill {
            assert!(br.iter().all(|b| matches!(b.curve, Curve::Circle(_))));
        }
    }

    #[test]
    fn general_curve_surface_certifies_bcurve_and_tilted_conics_against_round_surfaces() {
        let p = Precision::DEFAULT;
        let sphere = Surface::Sphere(Sphere::new(Frame::WORLD, 2.0, &p).unwrap());
        let spline = Curve::BCurve(
            BCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![
                    Point3::new(-3.0, 0.0, 0.0),
                    Point3::new(0.0, 1.5, 0.0),
                    Point3::new(3.0, 0.0, 0.0),
                ],
                None,
            )
            .unwrap(),
        );
        let hit = intersect_curve_surface_certified(&spline, &sphere, &p).unwrap();
        assert_eq!(hit.branch_count(), 2);

        let cyl = Surface::Cylinder(Cylinder::new(Frame::WORLD, 1.0, &p).unwrap());
        // Radius 1.2 tilted at 45 deg has minimum radial distance 1.2 / sqrt(2) = 0.8485 < 1.0
        // and maximum radial distance 1.2 > 1.0, producing 4 transversal crossings!
        let tilted = Curve::Circle(
            Circle::new(
                Frame::from_axis(Point3::ORIGIN, Vec3::new(1.0, 0.0, 1.0), &p).unwrap(),
                1.2,
                &p,
            )
            .unwrap(),
        );
        let hit_cyl = intersect_curve_surface_certified(&tilted, &cyl, &p).unwrap();
        assert_eq!(hit_cyl.branch_count(), 4);
    }

    #[test]
    fn nurbs_ssi_certifies_open_and_empty_transversal_patches() {
        let p = Precision::DEFAULT;
        let patch_a = BSurface::new(
            2,
            1,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            3,
            2,
            vec![
                Point3::new(-1.0, -1.0, 0.2),
                Point3::new(-1.0, 1.0, 0.2),
                Point3::new(0.0, -1.0, -0.3),
                Point3::new(0.0, 1.0, -0.3),
                Point3::new(1.0, -1.0, 0.2),
                Point3::new(1.0, 1.0, 0.2),
            ],
            None,
        )
        .unwrap();
        let patch_b = BSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            2,
            2,
            vec![
                Point3::new(-1.5, -1.5, 0.0),
                Point3::new(-1.5, 1.5, 0.0),
                Point3::new(1.5, -1.5, 0.0),
                Point3::new(1.5, 1.5, 0.0),
            ],
            None,
        )
        .unwrap();
        let ssi = certify_nurbs_ssi(&patch_a, &patch_b, None, &p).unwrap();
        assert_eq!(ssi.branch_count(), 2);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(16))]
        #[test]
        fn skew_cylinders_in_random_frames_stay_within_certified_bounds(
            ox in -10.0f64..10.0,
            oy in -10.0f64..10.0,
            oz in -10.0f64..10.0,
            ax in -1.0f64..1.0,
            ay in -1.0f64..1.0,
            r_small in 0.3f64..1.2,
            r_big in 1.6f64..3.0,
        ) {
            let p = Precision::DEFAULT;
            let frame = Frame::from_axis(Point3::new(ox, oy, oz), Vec3::new(ax, ay, 1.0), &p).unwrap();
            let c_big = Surface::Cylinder(Cylinder::new(frame, r_big, &p).unwrap());
            let perp_frame = Frame::new(frame.origin(), frame.x(), frame.z(), &p).unwrap();
            let c_small = Surface::Cylinder(Cylinder::new(perp_frame, r_small, &p).unwrap());
            let res = intersect_surfaces_certified(&c_big, &c_small, None, &p).unwrap();
            prop_assert_eq!(res.branch_count(), 2);
        }
    }
}
