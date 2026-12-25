//! Trimmed translation sweeps with two copies of the generating section.
//! S(u,v) = C(u) + v D is affine in v. Only the u interpolation contributes
//! curvature error, even when one of the section edges has been split.

use super::{DiscretizedEdge, Tessellation, taylor_patch_bound};
use gensolid_core::{Error, Result, effective_tolerance};
use gensolid_geom::{BCurve, Circle, Curve, ParamRange, Surface, nurbs_bounds::bound_curve};
use gensolid_math::{Frame, Interval, Point2, Point3, Sign, Vec3, predicates::orient2d};
use gensolid_topo::{EdgeId, FaceId, Model, Sense};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

pub(super) fn iv(v: Vec3) -> [Interval; 3] {
    [v.x, v.y, v.z].map(Interval::point)
}

pub(super) fn norm(a: [Interval; 3]) -> f64 {
    (a[0].sqr() + a[1].sqr() + a[2].sqr()).hi().sqrt().next_up()
}

fn reciprocal(den: Interval) -> Result<Interval> {
    if den.sign() != Some(Sign::Positive) {
        return Err(Error::unsupported(
            "sweep requires a continuous first derivative",
        ));
    }
    Interval::new((1.0 / den.hi()).next_down(), (1.0 / den.lo()).next_up())
        .ok_or_else(|| Error::degenerate("unbounded sweep derivative"))
}

/// Differentiate the control polygon twice. The resulting spline lies in
/// the convex hull of these vectors. A repeated interior knot must not
/// destroy C1 continuity; otherwise this Taylor bound is not applicable.
fn spline_curvature(b: &BCurve) -> Result<f64> {
    if b.weights()
        .is_some_and(|w| w.windows(2).any(|a| a[0].to_bits() != a[1].to_bits()))
    {
        return Err(Error::unsupported(
            "nonuniform rational weights in swept profile",
        ));
    }
    let p = b.degree();
    if p == 1 && b.points().len() != 2 {
        return Err(Error::unsupported("piecewise linear sweep with corners"));
    }
    let knots = b.knots();
    let mut controls: Vec<_> = b.points().iter().map(|q| iv(q.to_vec())).collect();
    for level in 1..=p.min(2) {
        for i in 0..controls.len() - 1 {
            let width = Interval::point(knots[i + p + 1]) - Interval::point(knots[i + level]);
            let scale = Interval::point((p + 1 - level) as f64) * reciprocal(width)?;
            controls[i] = std::array::from_fn(|k| (controls[i + 1][k] - controls[i][k]) * scale);
        }
        controls.pop();
    }
    Ok(if p == 1 {
        0.0
    } else {
        controls.into_iter().map(norm).fold(0.0, f64::max)
    })
}

pub(super) fn boundary_second_derivative(
    model: &Model,
    edge: EdgeId,
    curve: &Curve,
) -> Result<Option<f64>> {
    if let Curve::BCurve(b) = curve {
        for &fin in &model.edge(edge)?.fins {
            let f = model.face(model.loop_(model.fin(fin)?.owner)?.face)?;
            if let Some(sid) = f.surface
                && matches!(model.geom().surface(sid)?, Surface::Swept(_))
            {
                return Ok(Some(spline_curvature(b)?));
            }
        }
    }
    Ok(None)
}

fn conic(curve: &Curve) -> Option<(&Frame, f64, f64)> {
    match curve {
        Curve::Circle(c) => Some((c.frame(), c.radius(), c.radius())),
        Curve::Ellipse(e) => Some((e.frame(), e.radii().0, e.radii().1)),
        _ => None,
    }
}

/// Project a translated boundary onto the sweep. Equal knots and weights
/// preserve the parameter exactly. The largest control displacement bounds
/// the residual everywhere by convexity of the basis.
fn section_offset(profile: &Curve, curve: &Curve, direction: Vec3, tolerance: f64) -> Result<f64> {
    let offset = |v: Vec3| v.dot(direction) / direction.length_squared();
    let residual = |a: Point3, b: Point3, v: f64| {
        let (a, b, d) = (iv(a.to_vec()), iv(b.to_vec()), iv(direction));
        norm(std::array::from_fn(|k| {
            b[k] - a[k] - d[k] * Interval::point(v)
        }))
    };
    let (v, err) = if let (Curve::BCurve(a), Curve::BCurve(b)) = (profile, curve)
        && a.degree() == b.degree()
        && a.knots() == b.knots()
        && a.weights() == b.weights()
    {
        let v = offset(b.points()[0] - a.points()[0]);
        let err = a
            .points()
            .iter()
            .zip(b.points())
            .map(|(&x, &y)| residual(x, y, v))
            .fold(0.0, f64::max);
        (v, err)
    } else if let (Some((a, ra, sa)), Some((b, rb, sb))) = (conic(profile), conic(curve))
        && a.x() == b.x()
        && a.y() == b.y()
        && ra.to_bits() == rb.to_bits()
        && sa.to_bits() == sb.to_bits()
    {
        let v = offset(b.origin() - a.origin());
        (v, residual(a.origin(), b.origin(), v))
    } else {
        return Err(Error::unsupported(
            "swept boundary differs from the generating profile",
        ));
    };
    if !v.is_finite() || err > tolerance {
        return Err(Error::unsupported(
            "swept boundary translation exceeds edge tolerance",
        ));
    }
    Ok(v)
}

// Reduce by a power of two. Enclose the sine and cosine polynomials on
// [-1, 1], widen by the last included term, then undo the halvings.
pub(super) fn conic_basis(u: f64) -> Result<(Interval, Interval)> {
    let x = Interval::point(u) * Interval::point(1.0 / 16.0);
    if !u.is_finite() || u.abs() > 16.0 {
        return Err(Error::unsupported("sweep angle outside certified interval"));
    }
    let (mut s, mut c) = (x, Interval::point(1.0));
    let (mut ds, mut dc) = (s, c);
    for k in 1..=12 {
        let n = f64::from(2 * k);
        ds = -ds * x.sqr() * reciprocal(Interval::point(n * (n + 1.0)))?;
        dc = -dc * x.sqr() * reciprocal(Interval::point(n * (n - 1.0)))?;
        s = s + ds;
        c = c + dc;
    }
    let tail = Interval::new(-1.0, 1.0).ok_or_else(|| Error::internal("invalid sine enclosure"))?;
    s = s + ds * tail;
    c = c + dc * tail;
    for _ in 0..4 {
        (s, c) = (Interval::point(2.0) * s * c, c.sqr() - s.sqr());
    }
    Ok((s, c))
}

fn section_point(profile: &Curve, u: f64) -> Result<[Interval; 3]> {
    if let Curve::BCurve(b) = profile {
        return Ok(bound_curve(b, ParamRange::bounded(u, u))?.point);
    }
    let (frame, a, b) =
        conic(profile).ok_or_else(|| Error::unsupported("unknown swept section"))?;
    let (s, c) = conic_basis(u)?;
    let (o, x, y) = (iv(frame.origin().to_vec()), iv(frame.x()), iv(frame.y()));
    Ok(std::array::from_fn(|k| {
        o[k] + x[k] * Interval::point(a) * c + y[k] * Interval::point(b) * s
    }))
}

type Node = (Point2, usize);

/// A trim circle may have a different angular origin or an opposite axis.
/// Map its parameter t to phase ± t on the cylinder. The constant, cosine
/// and sine coefficients enclose the displacement along the entire arc.
fn cylinder_arc(
    carrier: &Circle,
    arc: &Circle,
    params: &[f64],
    start: &mut Option<f64>,
    tolerance: f64,
) -> Result<(f64, f64, bool)> {
    let a = carrier.frame();
    let b = arc.frame();
    let (az, bz) = (iv(a.z()), iv(b.z()));
    let reverse = match (az[0] * bz[0] + az[1] * bz[1] + az[2] * bz[2]).sign() {
        Some(Sign::Positive) => false,
        Some(Sign::Negative) => true,
        _ => {
            return Err(Error::unsupported(
                "indeterminate cylinder trim orientation",
            ));
        }
    };
    let phase = b.x().dot(a.y()).atan2(b.x().dot(a.x()));
    let first = if reverse {
        params.last().map(|&t| -t)
    } else {
        params.first().copied()
    }
    .ok_or_else(|| Error::degenerate("missing cylinder trim samples"))?;
    let u = first + phase;
    let phase = phase + ((*start.get_or_insert(u) - u) / TAU).round() * TAU;
    let v = (b.origin() - a.origin()).dot(a.z());
    let (s, c) = conic_basis(phase)?;
    let (o, p) = (iv(a.origin().to_vec()), iv(b.origin().to_vec()));
    let (x, y) = (iv(a.x()), iv(a.y()));
    let (bx, by) = (iv(b.x()), iv(b.y()));
    let r = Interval::point(carrier.radius());
    let q = Interval::point(arc.radius());
    let err_o = norm(std::array::from_fn(|k| {
        o[k] + az[k] * Interval::point(v) - p[k]
    }));
    let err_x = norm(std::array::from_fn(|k| {
        r * (c * x[k] + s * y[k]) - q * bx[k]
    }));
    let err_y = norm(std::array::from_fn(|k| {
        let t = r * (c * y[k] - s * x[k]);
        (if reverse { -t } else { t }) - q * by[k]
    }));
    let err = ((err_o + err_x).next_up() + err_y).next_up();
    if !err.is_finite() || err > tolerance {
        return Err(Error::unsupported(
            "cylinder trim is not a translated circular arc",
        ));
    }
    Ok((v, phase, reverse))
}

pub(super) fn tessellate(
    model: &Model,
    face_id: FaceId,
    profile: &Curve,
    direction: Vec3,
    out: bool,
    edge_map: &BTreeMap<EdgeId, DiscretizedEdge>,
    mesh: &mut Tessellation,
) -> Result<()> {
    let face = model.face(face_id)?;
    let h = if let Curve::BCurve(b) = profile {
        spline_curvature(b)?
    } else if let Some((f, a, b)) = conic(profile) {
        let x = Interval::point(norm(iv(f.x()))) * Interval::point(a);
        let y = Interval::point(norm(iv(f.y()))) * Interval::point(b);
        (x.sqr() + y.sqr()).hi().sqrt().next_up()
    } else {
        return Err(Error::unsupported("unknown swept profile"));
    };
    let dir = iv(direction);
    let same_as_surf = (face.sense == Sense::Positive) == out;
    let mut rows: [Vec<Vec<Node>>; 2] = [Vec::new(), Vec::new()];
    let mut ends = BTreeSet::new();
    let mut residual = 0.0_f64;
    let mut max_bound = mesh.interpolation_bound;
    let mut arc_start = None;
    let cylinder = matches!(
        face.surface.map(|s| model.geom().surface(s)).transpose()?,
        Some(Surface::Cylinder(_))
    );
    for &lid in &face.loops {
        for &fid in &model.loop_(lid)?.fins {
            let fin = model.fin(fid)?;
            let edge = model.edge(fin.edge)?;
            let forward = (fin.sense == Sense::Positive) == out;
            let curve = model.geom().curve(
                edge.curve
                    .ok_or_else(|| Error::invalid_argument("missing swept edge"))?,
            )?;
            let de = edge_map
                .get(&fin.edge)
                .ok_or_else(|| Error::internal("missing swept samples"))?;
            let (ids, params, bound) = match de {
                DiscretizedEdge::Bounded {
                    verts,
                    params,
                    bound,
                }
                | DiscretizedEdge::Ring {
                    verts,
                    params,
                    bound,
                } => (verts, params, *bound),
            };
            max_bound = max_bound.max(bound);
            if let Curve::Line(line) = curve {
                let g = iv(line.direction());
                let transverse = norm([
                    g[1] * dir[2] - g[2] * dir[1],
                    g[2] * dir[0] - g[0] * dir[2],
                    g[0] * dir[1] - g[1] * dir[0],
                ]);
                if transverse > model.precision().angular() {
                    return Err(Error::unsupported("oblique trim on swept face"));
                }
                let [a, b] = ids[..] else {
                    return Err(Error::unsupported("invalid sweep generator"));
                };
                if !ends.insert(if forward { (a, b) } else { (b, a) }) {
                    return Err(Error::unsupported("repeated sweep generator"));
                }
                continue;
            }
            let tol = effective_tolerance(edge.tolerance, model.precision());
            let (v, phase, reverse) = match (profile, curve) {
                (Curve::Circle(c), Curve::Circle(a)) if cylinder => {
                    cylinder_arc(c, a, params, &mut arc_start, tol)?
                }
                _ => (section_offset(profile, curve, direction, tol)?, 0., false),
            };
            let mut row = Vec::with_capacity(params.len());
            for (&t, &id) in params.iter().zip(ids.iter().cycle()) {
                let u = if reverse { phase - t } else { phase + t };
                let q = section_point(profile, u)?;
                let vertex = iv(mesh.vertices[id].to_vec());
                let dist = norm(std::array::from_fn(|k| {
                    q[k] + dir[k] * Interval::point(v) - vertex[k]
                }));
                if !dist.is_finite() {
                    return Err(Error::degenerate("unbounded sweep evaluation"));
                }
                residual = residual.max(dist);
                row.push((Point2::new(u, if same_as_surf { v } else { -v }), id));
            }
            if reverse {
                row.reverse();
            }
            rows[usize::from(forward == reverse)].push(row);
        }
    }
    let [a, b] = rows;
    let lower = join(a)?;
    let upper = join(b)?;
    let (l, r) = (lower.len() - 1, upper.len() - 1);
    if lower[0].1 == lower[l].1 && upper[0].1 == upper[r].1 {
        if face.loops.len() != 2 || !ends.is_empty() {
            return Err(Error::unsupported("unexpected closed sweep trims"));
        }
    } else if face.loops.len() != 1
        || ends != BTreeSet::from([(upper[0].1, lower[0].1), (lower[l].1, upper[r].1)])
    {
        return Err(Error::unsupported(
            "swept sections require two matching generator edges",
        ));
    }
    // Commit only after every strip triangle has passed. In particular, a
    // cylinder with arbitrary trimming can still use the general UV path.
    let mut triangles = Vec::with_capacity(l + r);
    let (mut i, mut j) = (0, 0);
    while i < l || j < r {
        let (a, ia) = lower[i];
        let (b, ib) = upper[j];
        let (c, ic) = if j == r || (i < l && !lower[i + 1].0.x.total_cmp(&upper[j + 1].0.x).is_gt())
        {
            i += 1;
            lower[i]
        } else {
            j += 1;
            upper[j]
        };
        if orient2d(a, c, b) != Some(Sign::Positive) || ia == ib || ia == ic || ib == ic {
            return Err(Error::degenerate("inverted or collapsed sweep triangle"));
        }
        let span = (a.x.max(b.x).max(c.x) - a.x.min(b.x).min(c.x)).next_up();
        let bound = (taylor_patch_bound([h, 0.0, 0.0], span, 0.0) + residual).next_up();
        max_bound = max_bound.max(bound);
        triangles.push([ia, ic, ib]);
    }
    mesh.interpolation_bound = max_bound;
    mesh.triangles.extend(triangles);
    Ok(())
}

fn join(mut parts: Vec<Vec<Node>>) -> Result<Vec<Node>> {
    if parts.iter().any(|p| p.len() < 2) || parts.is_empty() {
        return Err(Error::unsupported("missing swept section"));
    }
    parts.sort_by(|a, b| a[0].0.x.total_cmp(&b[0].0.x));
    let mut nodes = Vec::new();
    for part in parts {
        if !nodes.is_empty() {
            if nodes.last() != part.first() {
                return Err(Error::unsupported("non-contiguous swept section"));
            }
            nodes.pop();
        }
        nodes.extend(part);
    }
    Ok(nodes)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::{body_tessellate, body_tessellate_with_edges};
    use gensolid_core::{Precision, Tolerance};
    use gensolid_geom::{Cylinder, Line, Swept};
    use gensolid_topo::{Body, BodyId, BodyKind, Edge, Face, Fin, Loop, Region, Shell, Vertex};
    use proptest::prelude::*;

    fn sheet(model: &mut Model, profile: BCurve, d: Vec3, h: f64) -> Result<BodyId> {
        let p = *model.precision();
        let mut raw = model.raw();
        let top = BCurve::new(
            profile.degree(),
            profile.knots().to_vec(),
            profile.points().iter().map(|&q| q + d * h).collect(),
            None,
        )?;
        let a = profile.eval(0.).point;
        let b = profile.eval(1.).point;
        let section = raw.geom_mut().add_curve(Curve::BCurve(profile))?;
        let sid = raw
            .geom_mut()
            .add_surface(Surface::Swept(Swept::new(section, d, &p)?))?;
        let body = raw.insert_body(Body {
            kind: BodyKind::Sheet,
            regions: vec![],
        })?;
        let region = raw.insert_region(Region {
            body,
            solid: false,
            shells: vec![],
        })?;
        let shell = raw.insert_shell(Shell {
            region,
            faces: vec![],
            wire_edges: vec![],
            acorn_vertices: vec![],
        })?;
        let face = raw.insert_face(Face {
            surface: Some(sid),
            sense: Sense::Positive,
            front: Some(shell),
            back: None,
            loops: vec![],
        })?;
        let lid = raw.insert_loop(Loop { face, fins: vec![] })?;
        raw.body_mut(body)?.regions.push(region);
        raw.region_mut(region)?.shells.push(shell);
        raw.shell_mut(shell)?.faces.push(face);
        raw.face_mut(face)?.loops.push(lid);
        let corners = [a, b, b + d * h, a + d * h]
            .into_iter()
            .map(|point| {
                raw.insert_vertex(Vertex {
                    point,
                    tolerance: None,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let curves = [
            section,
            raw.geom_mut()
                .add_curve(Curve::Line(Line::through(b, b + d * h, &p)?))?,
            raw.geom_mut().add_curve(Curve::BCurve(top))?,
            raw.geom_mut()
                .add_curve(Curve::Line(Line::through(a, a + d * h, &p)?))?,
        ];
        for ((i, j, sense), curve) in [
            (0, 1, Sense::Positive),
            (1, 2, Sense::Positive),
            (3, 2, Sense::Negative),
            (0, 3, Sense::Negative),
        ]
        .into_iter()
        .zip(curves)
        {
            let edge = raw.insert_edge(Edge {
                start: Some(corners[i]),
                end: Some(corners[j]),
                curve: Some(curve),
                fins: vec![],
                tolerance: None,
            })?;
            let fin = raw.insert_fin(Fin {
                owner: lid,
                edge,
                sense,
            })?;
            raw.edge_mut(edge)?.fins.push(fin);
            raw.loop_mut(lid)?.fins.push(fin);
        }
        Ok(body)
    }

    #[test]
    fn cylinder_arc_with_reversed_axis_and_offset_seam_has_radial_normals() -> Result<()> {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);
        let chord = Tolerance::new(0.01, &p)?;
        // Reuse the four-sided sheet incidence, replacing both section curves
        // and its surface. The lower arc runs backwards and the upper arc
        // ends at its own parameter seam.
        let chord_line = BCurve::new(
            1,
            vec![0., 0., 1., 1.],
            vec![Point3::new(1., 0., 0.), Point3::new(0., 1., 0.)],
            None,
        )?;
        let body = sheet(&mut model, chord_line, Vec3::Z, 1.)?;
        let face = model.body_faces(body)?[0];
        let fins = model.loop_(model.face(face)?.loops[0])?.fins.clone();
        let mut raw = model.raw();
        let surface =
            raw.geom_mut()
                .add_surface(Surface::Cylinder(Cylinder::new(Frame::WORLD, 1., &p)?))?;
        raw.face_mut(face)?.surface = Some(surface);
        for (fin, z, axis) in [(fins[0], 0., -Vec3::Z), (fins[2], 1., Vec3::Z)] {
            let f = Frame::new(Point3::new(0., 0., z), axis, Vec3::Y, &p)?;
            let arc = raw
                .geom_mut()
                .add_curve(Curve::Circle(Circle::new(f, 1., &p)?))?;
            let eid = raw.fin_mut(fin)?.edge;
            let edge = raw.edge_mut(eid)?;
            edge.curve = Some(arc);
            if fin == fins[0] {
                std::mem::swap(&mut edge.start, &mut edge.end);
                raw.fin_mut(fin)?.sense = Sense::Negative;
            }
        }
        let (mesh, lines) = body_tessellate_with_edges(&model, body, chord)?;
        assert!(mesh.deviation_bound() <= chord.value());
        assert_eq!(lines.len(), mesh.triangles.len() + 2);
        let mut incidence = BTreeMap::new();
        for &[a, b, c] in &mesh.triangles {
            let [u, v, w] = [a, b, c].map(|i| mesh.vertices[i]);
            let normal = (v - u).cross(w - u);
            assert!(normal.dot(u.to_vec()) > 0.);
            assert!(normal.z.abs() <= p.angular() * normal.length());
            for (i, j) in [(a, b), (b, c), (c, a)] {
                *incidence.entry((i.min(j), i.max(j))).or_insert(0) += 1;
            }
        }
        for [a, b] in lines {
            assert_eq!(incidence.remove(&(a.min(b), a.max(b))), Some(1));
        }
        assert!(incidence.values().all(|&count| count == 2));
        Ok(())
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(12))]
        #[test]
        fn translated_spline_sheet_keeps_true_centroid_error_below_bound(
            r in 0.1f64..2., h in 0.1f64..3., x in -2.0f64..2., y in -2.0f64..2., bend in 0.1f64..0.7
        ) {
            let p=Precision::DEFAULT;
            let mut m=Model::new(p);
            let f=Frame::from_axis(Point3::new(x,y,x+y),Vec3::new(y,x,1.),&p).unwrap();
            let o=f.origin();
            let curve=BCurve::new(2,vec![0.,0.,0.,1.,1.,1.],
                vec![o,o+f.x()*(r/2.)+f.y()*bend,o+f.x()*r],None).unwrap();
            let body=sheet(&mut m,curve.clone(),f.z(),h).unwrap();
            let chord=Tolerance::new(r/128.,&p).unwrap();
            let mesh=body_tessellate(&m,body,chord).unwrap();
            prop_assert!(mesh.deviation_bound()<=chord.value());
            prop_assert_eq!(mesh.triangles.len()+2,mesh.vertices.len());
            for &[a,b,c] in &mesh.triangles {
                let [a,b,c]=[a,b,c].map(|i|mesh.vertices[i]-o);
                let q=(a+b+c)/3.;
                let exact=curve.eval(q.dot(f.x())/r).point+f.z()*q.dot(f.z());
                prop_assert!(exact.distance(o+q)<=mesh.deviation_bound());
            }
        }
    }

    #[test]
    fn singular_or_mismatched_spline_sections_are_rejected() -> Result<()> {
        let points = vec![
            Point3::ORIGIN,
            Point3::new(1., 1., 0.),
            Point3::new(2., 0., 0.),
        ];
        let knots = vec![0., 0., 0., 1., 1., 1.];
        let rat = BCurve::new(2, knots.clone(), points.clone(), Some(vec![1., 2., 1.]))?;
        assert!(spline_curvature(&rat).is_err());
        let angular = BCurve::new(1, vec![0., 0., 0.5, 1., 1.], points.clone(), None)?;
        assert!(spline_curvature(&angular).is_err());
        let a = Curve::BCurve(BCurve::new(2, knots.clone(), points.clone(), None)?);
        let mut lifted: Vec<_> = points.iter().map(|&q| q + Vec3::Z).collect();
        lifted[1] = lifted[1] + Vec3::X;
        let b = Curve::BCurve(BCurve::new(2, knots, lifted, None)?);
        assert!(section_offset(&a, &b, Vec3::Z, Precision::DEFAULT.linear()).is_err());
        Ok(())
    }
}
