//! Display-only XT curves and face boundaries, without creating or validating bodies.
pub mod surface;
mod thread;
pub mod topology;
mod traces;

use crate::import::parser_error;
use crate::preview_schema::base;
use gensolid_core::{Error, ErrorCode, Precision};
use gensolid_geom::{BCurve, BSurface, Sphere, Torus};
use gensolid_math::{Frame, Point3};
use parasolid_core::{
    DocumentLimits, FieldValue as V, InspectionLimits, RawNode, SchemaKey, SchemaProvider, parse_xt,
};
use std::collections::HashMap;
use std::f64::consts::TAU;
use traces::FinTraces;

type Nodes<'a> = HashMap<u32, &'a RawNode>;
type Ends = Option<(Point3, Point3)>;

fn field<'a>(n: &'a RawNode, name: &str) -> Option<&'a [V]> {
    n.fields
        .iter()
        .find(|f| f.definition.name == name)
        .map(|f| f.values.as_slice())
}
fn link<'a>(nodes: &Nodes<'a>, n: &RawNode, key: &str) -> Option<&'a RawNode> {
    match field(n, key)? {
        [V::PointerIndex(i)] => nodes.get(i).copied(),
        _ => None,
    }
}
fn scalar(n: &RawNode, key: &str) -> Option<f64> {
    match field(n, key)? {
        [V::Double(Some(v))] if v.is_finite() => Some(*v),
        _ => None,
    }
}
fn count(n: &RawNode, key: &str) -> Option<usize> {
    match field(n, key)? {
        [V::Integer(Some(v))] => usize::try_from(*v).ok(),
        [V::ShortInteger(Some(v))] => usize::try_from(*v).ok(),
        _ => None,
    }
}
fn point(v: &V) -> Option<Point3> {
    let (V::Vector([Some(x), Some(y), Some(z)])
    | V::IntersectionPoint([Some(x), Some(y), Some(z)])) = v
    else {
        return None;
    };
    let p = Point3::new(*x, *y, *z);
    p.is_finite().then_some(p)
}
fn xyz(n: &RawNode, key: &str) -> Option<Point3> {
    point(field(n, key)?.first()?)
}
fn negative(n: &RawNode) -> bool {
    matches!(field(n, "orientation"), Some([V::Character(b'-')]))
}
fn vertex(nodes: &Nodes, fin: &RawNode) -> Option<Point3> {
    let v = link(nodes, fin, "end_vertex")?;
    xyz(link(nodes, v, "point_ref")?, "position")
}

fn frame(n: &RawNode, origin: &str, axis: &str) -> Option<Frame> {
    Frame::new(
        xyz(n, origin)?,
        xyz(n, axis)?.to_vec(),
        xyz(n, "x_direction")?.to_vec(),
        &Precision::DEFAULT,
    )
    .ok()
}

// Angles here only select the display samples on an existing XT edge.
// No solid or topological relation is inferred from sampled geometry.
fn arc(frame: Frame, rx: f64, ry: f64, ends: Ends, fine: bool) -> Vec<Point3> {
    let angle = |p: Point3| {
        let r = p - frame.origin();
        (r.dot(frame.y()) / ry).atan2(r.dot(frame.x()) / rx)
    };
    let (start, sweep) = if let Some((a, b)) = ends {
        let start = angle(a);
        let sweep = if a.distance(b) <= Precision::DEFAULT.linear() {
            TAU
        } else {
            (angle(b) - start).rem_euclid(TAU)
        };
        (start, sweep)
    } else {
        (0., TAU)
    };
    arc_interval(frame, rx, ry, start, sweep, fine)
}

fn arc_interval(frame: Frame, rx: f64, ry: f64, start: f64, sweep: f64, fine: bool) -> Vec<Point3> {
    let segs = if fine {
        // Use a chord height below linear precision at close clearances.
        let radius = rx.abs().max(ry.abs());
        let precision = Precision::DEFAULT;
        let height = (precision.default_local() * sweep.abs() / TAU).max(precision.solver());
        let step = 2. * (1. - height / radius).clamp(-1., 1.).acos();
        ((sweep.abs() / step).ceil() as usize).clamp(3, 8192)
    } else {
        ((sweep.abs() / TAU * 80.).ceil() as usize).clamp(3, 80)
    };
    (0..=segs)
        .map(|i| {
            // Near a tangency the available clearance vanishes at the
            // common endpoint. Concentrate extra samples at both ends.
            let t = i as f64 / segs as f64;
            let t = if fine && sweep.abs() < std::f64::consts::PI {
                t * t * (3. - 2. * t)
            } else {
                t
            };
            let (s, c) = (start + sweep * t).sin_cos();
            frame.origin() + frame.x() * (rx * c) + frame.y() * (ry * s)
        })
        .collect()
}

fn knots(nodes: &Nodes, n: &RawNode, prefix: &str, expected: usize) -> Option<Vec<f64>> {
    let values = field(link(nodes, n, &format!("{prefix}knots"))?, "knots")?;
    let mult = field(
        link(nodes, n, &format!("{prefix}multiplicities"))?,
        "multiplicities",
    )?;
    // Backing arrays in Onshape exports can contain spare capacity.
    let length = count(n, &format!("{prefix}knot_count"))?;
    let (values, mult) = (values.get(..length)?, mult.get(..length)?);
    let mut out = Vec::new();
    for (v, m) in values.iter().zip(mult) {
        let (V::Double(Some(v)), V::ShortInteger(Some(m))) = (v, m) else {
            return None;
        };
        let copies = usize::try_from(*m).ok()?;
        if out.len() + copies > expected {
            return None;
        }
        out.extend(std::iter::repeat_n(*v, copies));
    }
    (out.len() == expected).then_some(out)
}
fn poles(nodes: &Nodes, n: &RawNode, dim: usize) -> Option<(Vec<Point3>, Option<Vec<f64>>)> {
    let rational = matches!(field(n, "rational")?, [V::Logical(true)]);
    let size = count(n, "vertex_dimension")?;
    if size != dim + usize::from(rational) {
        return None;
    }
    let values = field(link(nodes, n, "control_vertices")?, "vertices")?;
    let get = |v: &V| {
        if let V::Double(Some(x)) = v {
            Some(*x)
        } else {
            None
        }
    };
    let mut points = Vec::new();
    let mut weights = rational.then(Vec::new);
    let n_poles = if n.node_type == 126 {
        count(n, "u_control_count")?.checked_mul(count(n, "v_control_count")?)?
    } else {
        count(n, "control_count")?
    };
    let values = values.get(..n_poles.checked_mul(size)?)?;
    for row in values.chunks_exact(size) {
        let w = if let Some(ws) = &mut weights {
            let w = get(&row[dim])?;
            ws.push(w);
            w
        } else {
            1.
        };
        let z = if dim == 3 { get(&row[2])? / w } else { 0. };
        points.push(Point3::new(get(&row[0])? / w, get(&row[1])? / w, z));
    }
    Some((points, weights))
}
fn spline(nodes: &Nodes, c: &RawNode, dim: usize) -> Option<BCurve> {
    let n = link(nodes, c, "nurbs_ref")?;
    let d = count(n, "degree")?;
    if d > 64 {
        return None;
    }
    let (pts, ws) = poles(nodes, n, dim)?;
    BCurve::new(d, knots(nodes, n, "", pts.len() + d + 1)?, pts, ws).ok()
}
fn patch(nodes: &Nodes, s: &RawNode) -> Option<BSurface> {
    let n = link(nodes, s, "nurbs_ref")?;
    let (p, q) = (count(n, "u_degree")?, count(n, "v_degree")?);
    if p > 64 || q > 64 {
        return None;
    }
    let (u, v) = (count(n, "u_control_count")?, count(n, "v_control_count")?);
    let (pts, ws) = poles(nodes, n, 3)?;
    BSurface::new(
        p,
        q,
        knots(nodes, n, "u_", u + p + 1)?,
        knots(nodes, n, "v_", v + q + 1)?,
        u,
        v,
        pts,
        ws,
    )
    .ok()
}
fn wraps(nodes: &Nodes, c: &RawNode) -> bool {
    link(nodes, c, "nurbs_ref").is_some_and(|n| {
        ["periodic", "closed"]
            .iter()
            .any(|name| matches!(field(n, name), Some([V::Logical(true)])))
    })
}

fn sampled(c: &BCurve, range: Option<(f64, f64)>, periodic: bool, fine: bool) -> Vec<Point3> {
    let domain = c.range();
    let (a, b) = range.unwrap_or((domain.lo, domain.hi));
    let segments = (c.points().len() * 6).clamp(24, 512) * if fine { 8 } else { 1 };
    (0..=segments)
        .map(|i| {
            let mut t = a + (b - a) * i as f64 / segments as f64;
            if periodic && !(domain.lo..=domain.hi).contains(&t) {
                t = domain.lo + (t - domain.lo).rem_euclid(domain.hi - domain.lo);
            }
            c.eval(t).point
        })
        .collect()
}

// Numerical projection onto a display polyline, never used to decide
// topology. Retain *every* interior sample, even if both ends are near
// the same chart point on different segments.
fn chart(points: Vec<Point3>, ends: Ends) -> Option<Vec<Point3>> {
    if points.len() < 2 || !points.iter().all(|p| p.is_finite()) {
        return None;
    }
    let Some((start, end)) = ends else {
        return Some(points);
    };
    let nearest = |target: Point3| {
        points
            .windows(2)
            .enumerate()
            .filter_map(|(i, pair)| {
                let axis = pair[1] - pair[0];
                let t = ((target - pair[0]).dot(axis) / axis.dot(axis)).clamp(0., 1.);
                let distance = target.distance(pair[0] + axis * t);
                distance.is_finite().then_some((i as f64 + t, distance))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(t, _)| t)
    };
    if start.distance(end) <= Precision::DEFAULT.linear() {
        // A closed chart need not begin at the edge's topological seam.
        // Rotate the transmitted samples, retaining the old seam once.
        let first = points.first()?;
        if first.distance(start) <= Precision::DEFAULT.linear()
            || first.distance(*points.last()?) > Precision::DEFAULT.linear()
        {
            return Some(points);
        }
        let cut = nearest(start)?;
        let mut out = vec![start];
        out.extend_from_slice(points.get(cut.floor() as usize + 1..points.len() - 1)?);
        out.extend_from_slice(points.get(..cut.ceil() as usize)?);
        out.push(end);
        return Some(out);
    }
    let (from, to) = (nearest(start)?, nearest(end)?);
    if (to - from).abs() <= Precision::DEFAULT.solver() {
        return None;
    }
    let mut out = vec![start];
    let after = |t: f64| t.floor() as usize + 1;
    let before = |t: f64| t.ceil() as usize;
    if from < to {
        out.extend_from_slice(points.get(after(from)..before(to))?);
    } else if points.first()?.distance(*points.last()?) <= Precision::DEFAULT.linear() {
        out.extend_from_slice(points.get(after(from)..)?);
        if before(to) > 1 {
            out.extend_from_slice(points.get(1..before(to))?);
        }
    } else {
        out.extend(points.get(after(to)..before(from))?.iter().rev().copied());
    }
    out.push(end);
    Some(out)
}

fn chart_values<'a>(nodes: &Nodes<'a>, curve: &RawNode) -> Option<&'a [V]> {
    let chart = link(nodes, curve, "chart_ref")?;
    field(chart, "sample_positions")?.get(..count(chart, "chart_count")?)
}

// A round blend's constant-spine-parameter section is a circular arc.
// A contact point on its supporting spline provides an independent
// normal-offset center when the spine chart has no sample at this section.
fn contact_center(nodes: &Nodes, surface: &RawNode, p: Point3, offset: f64) -> Option<Point3> {
    if surface.node_type != 124 {
        return None;
    }
    let mut store = gensolid_geom::GeomStore::new();
    let sid = store
        .add_surface(gensolid_geom::Surface::BSurface(patch(nodes, surface)?))
        .ok()?;
    let q = store.project_to_surface(sid, p, &Precision::DEFAULT).ok()?;
    if q.distance > Precision::DEFAULT.linear() {
        return None;
    }
    let eval = store.eval_surface(sid, q.u, q.v).ok()?;
    let n = eval
        .du
        .cross(eval.dv)
        .normalized(Precision::DEFAULT.solver())?;
    Some(eval.point + n * if negative(surface) { -offset } else { offset })
}

fn round_section(
    nodes: &Nodes,
    surface: &RawNode,
    (a, b): (Point3, Point3),
    uv: &BCurve,
    samples: &[Point3],
) -> Option<Vec<Point3>> {
    let p = Precision::DEFAULT;
    if !matches!(field(surface, "blend_kind")?, [V::Character(b'R')])
        || uv.degree() != 1
        || uv.points().len() != 2
    {
        return None;
    }
    let [V::Double(Some(offset)), V::Double(Some(other))] = field(surface, "offsets")? else {
        return None;
    };
    let r = offset.abs();
    if !r.is_finite() || r <= p.linear() || (offset - other).abs() > p.linear() {
        return None;
    }
    let (lo, hi) = (samples.first()?, samples.last()?);
    // Require the entire transverse section, from one support to the other.
    if (hi.x - lo.x).abs() > p.solver()
        || lo.y.min(hi.y).abs() > p.angular()
        || (lo.y.max(hi.y) - 1.).abs() > p.angular()
    {
        return None;
    }
    let matches =
        |q: &Point3| (q.distance(a) - r).abs().max((q.distance(b) - r).abs()) <= p.linear();
    let spine = link(nodes, surface, "spine_curve")?;
    let center = chart_values(nodes, spine)?
        .iter()
        .filter_map(point)
        .find(matches)
        .or_else(|| {
            field(surface, "support_surfaces")?.iter().find_map(|v| {
                let V::PointerIndex(index) = v else {
                    return None;
                };
                let support = nodes.get(index)?;
                [a, b]
                    .into_iter()
                    .filter_map(|pt| contact_center(nodes, support, pt, *offset))
                    .find(matches)
            })
        })?;
    let start = (a - center).normalized(p.linear())?;
    let end = (b - center).normalized(p.linear())?;
    let normal = start.cross(end).normalized(p.angular())?;
    let f = Frame::new(center, normal, start, &p).ok()?;
    Some(arc(f, r, r, Some((a, b)), false))
}

/// Sample a pcurve on an extruded or revolved generator. The first
/// coordinate addresses the profile, the second is distance or angle.
fn generator_samples(nodes: &Nodes, surface: &RawNode, uv: &[Point3]) -> Option<Vec<Point3>> {
    let profile = link(nodes, surface, "profile_curve")?;
    let profile_points: Vec<Point3> = match profile.node_type {
        30 => {
            let start = xyz(profile, "origin")?;
            let tangent = xyz(profile, "tangent")?.to_vec();
            uv.iter().map(|p| start + tangent * p.x).collect()
        }
        134 => {
            let curve = spline(nodes, profile, 3)?;
            uv.iter().map(|p| curve.eval(p.x).point).collect()
        }
        _ => return None,
    };
    if surface.node_type == 67 {
        let axis = xyz(surface, "sweep_direction")?
            .to_vec()
            .normalized(Precision::DEFAULT.angular())?;
        return Some(
            profile_points
                .into_iter()
                .zip(uv)
                .map(|(q, p)| q + axis * p.y)
                .collect(),
        );
    }
    let origin = xyz(surface, "axis_origin")?;
    let axis = xyz(surface, "axis_direction")?
        .to_vec()
        .normalized(Precision::DEFAULT.angular())?;
    Some(
        profile_points
            .into_iter()
            .zip(uv)
            .map(|(q, p)| {
                let v = q - origin;
                let (s, c) = p.y.sin_cos();
                origin + v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1. - c))
            })
            .collect(),
    )
}

// A two-point intersection chart may span a curved section. For a plane
// cutting a spun surface, intersect parallel circles with the plane and
// choose the point closest to the source meridian at each profile station.
fn spun_plane_section(nodes: &Nodes, curve: &RawNode, points: &[Point3]) -> Option<Vec<Point3>> {
    use gensolid_math::Point2;
    let [a, b] = points else { return None };
    let [V::PointerIndex(first), V::PointerIndex(second)] = field(curve, "supporting_surfaces")?
    else {
        return None;
    };
    let (first, second) = (*nodes.get(first)?, *nodes.get(second)?);
    let (plane, spun, k) = match (first.node_type, second.node_type) {
        (50, 60 | 68) => (first, second, 2),
        (60 | 68, 50) => (second, first, 0),
        _ => return None,
    };
    let base = if spun.node_type == 60 {
        link(nodes, spun, "basis_surface")?
    } else {
        spun
    };
    if base.node_type != 68 {
        return None;
    }
    let data = link(nodes, curve, "intersection_data")?;
    if data.node_type != 204 || !matches!(field(data, "uv_type")?, [V::UnsignedByte(4)]) {
        return None;
    }
    let coords = field(data, "values")?;
    let value = |i: usize| match coords.get(i)? {
        V::Double(Some(n)) => Some(*n),
        _ => None,
    };
    let (u0, v0, u1, v1) = (value(k)?, value(k + 1)?, value(k + 4)?, value(k + 5)?);
    let p = Precision::DEFAULT;
    if (v0 - v1).abs() > p.angular() || (u1 - u0).abs() <= p.solver() {
        return None;
    }
    let geom = surface::decode(nodes, spun);
    if geom.eval(Point2::new(u0, v0))?.distance(*a) > p.linear()
        || geom.eval(Point2::new(u1, v1))?.distance(*b) > p.linear()
    {
        return None;
    }
    let origin = xyz(base, "axis_origin")?;
    let axis = xyz(base, "axis_direction")?
        .to_vec()
        .normalized(p.angular())?;
    let plane = frame(plane, "origin", "normal")?;
    let n = plane.z();
    let across = (n - axis * n.dot(axis)).normalized(p.angular())?;
    let along = axis.cross(across);
    let mut out = vec![*a];
    for i in 1..12 {
        let q = geom.eval(Point2::new(u0 + (u1 - u0) * i as f64 / 12., v0))?;
        let center = origin + axis * (q - origin).dot(axis);
        let r = q.distance(center);
        let h = (plane.origin() - center).dot(n) / n.dot(across);
        let width = (r * r - h * h).sqrt().copysign((q - center).dot(along));
        let pt = center + across * h + along * width;
        if !pt.is_finite() || plane.to_local(pt).z.abs() > p.linear() {
            return None;
        }
        out.push(pt);
    }
    out.push(*b);
    Some(out)
}
// Refine a transmitted plane / spline intersection in parameter space.
// The XT UV chart seeds each station. Keep a refinement only when every
// inserted sample evaluates on the spline and satisfies the plane equation.
fn spline_plane_section(nodes: &Nodes, curve: &RawNode, points: &[Point3]) -> Option<Vec<Point3>> {
    let [V::PointerIndex(first), V::PointerIndex(second)] = field(curve, "supporting_surfaces")?
    else {
        return None;
    };
    let (first, second) = (*nodes.get(first)?, *nodes.get(second)?);
    let (plane, spline, k) = match (first.node_type, second.node_type) {
        (50, 124) => (first, second, 2),
        (124, 50) => (second, first, 0),
        _ => return None,
    };
    let data = link(nodes, curve, "intersection_data")?;
    if data.node_type != 204
        || !matches!(field(data, "uv_type")?, [V::UnsignedByte(4)])
        || points.len() > 512
    {
        return None;
    }
    let coords = field(data, "values")?;
    let value = |i: usize| match coords.get(i)? {
        V::Double(Some(n)) if n.is_finite() => Some(*n),
        _ => None,
    };
    let geom = patch(nodes, spline)?;
    let p = Precision::DEFAULT;
    let plane = frame(plane, "origin", "normal")?;
    let n = plane.z();
    let mut out = Vec::new();
    let uv = |i: usize| Some((value(4 * i + k)?, value(4 * i + k + 1)?));
    let mut prev = uv(0)?;
    let (ur, vr) = geom.ranges();
    let mut valid = false;
    for (i, &pt) in points.iter().enumerate() {
        let (u1, v1) = uv(i)?;
        let ok = geom.eval(u1, v1).point.distance(pt) <= p.linear();
        // Intersection charts can overrun a B-spline knot domain before
        // the actual edge is trimmed. Refine only stations in the patch.
        if i > 0 && (valid || ok) {
            for j in 1..128 {
                let t = j as f64 / 128.;
                let mut u = prev.0 + (u1 - prev.0) * t;
                let mut v = prev.1 + (v1 - prev.1) * t;
                if !(ur.lo..=ur.hi).contains(&u) || !(vr.lo..=vr.hi).contains(&v) {
                    continue;
                }
                let mut q = geom.eval(u, v);
                for _ in 0..8 {
                    let residual = (q.point - plane.origin()).dot(n);
                    if residual.abs() <= p.solver() {
                        break;
                    }
                    let (a, b) = (q.du.dot(n), q.dv.dot(n));
                    if a.hypot(b) <= p.solver() {
                        return None;
                    }
                    let step = residual / (a * a + b * b);
                    u -= step * a;
                    v -= step * b;
                    q = geom.eval(u, v);
                }
                if !q.point.is_finite() || (q.point - plane.origin()).dot(n).abs() > p.linear() {
                    return None;
                }
                out.push(q.point);
            }
        }
        out.push(pt);
        prev = (u1, v1);
        valid = ok;
    }
    Some(out)
}

fn polyline(nodes: &Nodes, fin: &RawNode, c: &RawNode, fine: bool) -> Option<Vec<Point3>> {
    let other = link(nodes, fin, "radial_fin").or_else(|| link(nodes, fin, "backward_fin"));
    let mut ends = other.and_then(|f| vertex(nodes, f)).zip(vertex(nodes, fin));
    if negative(fin) != negative(c) {
        ends = ends.map(|(a, b)| (b, a))
    }
    let mut curve = c;
    let mut range = None;
    if c.node_type == 133 {
        ends = ends.or_else(|| xyz(c, "start_point").zip(xyz(c, "end_point")));
        range = scalar(c, "start_parameter").zip(scalar(c, "end_parameter"));
        curve = link(nodes, c, "basis_curve")?;
    }
    if curve.node_type == 137 {
        if let Some(original) = link(nodes, curve, "original_curve") {
            curve = original;
        } else {
            let parameter_curve = link(nodes, curve, "parameter_curve")?;
            let periodic = wraps(nodes, parameter_curve);
            let uv = spline(nodes, parameter_curve, 2)?;
            let surface = link(nodes, curve, "surface_ref")?;
            // A closed isoparameter on a periodic surface need not be a
            // periodic curve in UV. Lift a negative full-turn trim from
            // [lo, lo-period] to [hi, lo] before evaluating the UV spline.
            let domain = uv.range();
            let width = domain.hi - domain.lo;
            let range = range.map(|(a, b)| {
                if !periodic
                    && negative(curve)
                    && matches!(surface.node_type, 51..=54)
                    && (a - domain.lo).abs() <= Precision::DEFAULT.solver()
                    && (a - b - width).abs() <= Precision::DEFAULT.solver()
                    && ends.is_some_and(|(x, y)| x.distance(y) <= Precision::DEFAULT.linear())
                {
                    (domain.hi, domain.lo)
                } else {
                    (a, b)
                }
            });
            let st = sampled(&uv, range, periodic, fine);
            let pts: Vec<Point3> = match surface.node_type {
                124 => {
                    let s = patch(nodes, surface)?;
                    thread::isoparameter(nodes, fin, &s, &uv, range, fine)
                        .unwrap_or_else(|| st.iter().map(|p| s.eval(p.x, p.y).point).collect())
                }
                50 => {
                    let f = frame(surface, "origin", "normal")?;
                    st.iter()
                        .map(|p| f.origin() + f.x() * p.x + f.y() * p.y)
                        .collect()
                }
                53 => {
                    let sphere = Sphere::new(
                        frame(surface, "center", "axis")?,
                        scalar(surface, "radius")?,
                        &Precision::DEFAULT,
                    )
                    .ok()?;
                    st.iter().map(|p| sphere.eval(p.x, p.y).point).collect()
                }
                54 => {
                    let torus = Torus::new(
                        frame(surface, "center", "axis")?,
                        scalar(surface, "major_radius")?,
                        scalar(surface, "minor_radius")?,
                        &Precision::DEFAULT,
                    )
                    .ok()?;
                    st.iter().map(|p| torus.eval(p.x, p.y).point).collect()
                }
                56 => {
                    let section = xyz(c, "start_point").zip(xyz(c, "end_point")).or(ends)?;
                    round_section(nodes, surface, section, &uv, &st)?
                }
                60 => {
                    let basis = link(nodes, surface, "basis_surface")?;
                    if basis.node_type != 124 {
                        return None;
                    }
                    let patch = patch(nodes, basis)?;
                    let mut delta = scalar(surface, "offset")?;
                    if negative(basis) {
                        delta = -delta;
                    }
                    st.iter()
                        .map(|p| {
                            let eval = patch.eval(p.x, p.y);
                            let normal = eval
                                .du
                                .cross(eval.dv)
                                .normalized(Precision::DEFAULT.solver())?;
                            Some(eval.point + normal * delta)
                        })
                        .collect::<Option<Vec<_>>>()?
                }
                67 | 68 => generator_samples(nodes, surface, &st)?,
                51 | 52 => {
                    let f = frame(surface, "origin", "axis")?;
                    let r = scalar(surface, "radius")?;
                    let (sin, cos) = if surface.node_type == 52 {
                        (
                            scalar(surface, "sin_half_angle")?,
                            scalar(surface, "cos_half_angle")?,
                        )
                    } else {
                        (0., 1.)
                    };
                    st.iter()
                        .map(|p| {
                            let (s, c) = p.x.sin_cos();
                            // XT parameter V is axial displacement.
                            let radius = r + p.y * sin / cos;
                            f.origin() + f.x() * (radius * c) + f.y() * (radius * s) + f.z() * p.y
                        })
                        .collect()
                }
                _ => return None,
            };
            // A trimmed pcurve supplies its own 3D endpoints. Never display a
            // parameterization that demonstrably disagrees with both of them.
            if c.node_type == 133 {
                let margin = scalar(curve, "original_tolerance")
                    .unwrap_or_default()
                    .max(Precision::DEFAULT.linear());
                let a = xyz(c, "start_point")?;
                let b = xyz(c, "end_point")?;
                let (lo, hi) = (*pts.first()?, *pts.last()?);
                if a.distance(lo)
                    .max(b.distance(hi))
                    .min(a.distance(hi).max(b.distance(lo)))
                    > margin
                {
                    return None;
                }
            }
            return chart(pts, ends);
        }
    }
    match curve.node_type {
        30 => ends.map(|(a, b)| vec![a, b]),
        31 | 32 => {
            let f = frame(curve, "center", "normal")?;
            let (rx, ry) = if curve.node_type == 31 {
                let r = scalar(curve, "radius")?;
                (r, r)
            } else {
                (
                    scalar(curve, "major_radius")?,
                    scalar(curve, "minor_radius")?,
                )
            };
            // Trim parameters are signed in the underlying conic's chart.
            // Recovering the sweep solely from endpoints can choose the
            // complementary arc, especially with a reversed basis curve.
            Some(if let Some((a, b)) = range {
                arc_interval(f, rx, ry, a, b - a, fine)
            } else {
                arc(f, rx, ry, ends, fine)
            })
        }
        38 => {
            let mut samples = chart_values(nodes, curve)?
                .iter()
                .map(point)
                .collect::<Option<Vec<_>>>()?;
            if fine && let Some(refined) = spline_plane_section(nodes, curve, &samples) {
                samples = refined;
            }
            // A two-point intersection limit can extend beyond the last
            // chart sample. Join only through its shared chart endpoint.
            for (key, at_start) in [("start_limit", true), ("end_limit", false)] {
                let Some([u, v]) =
                    link(nodes, curve, key).and_then(|limit| field(limit, "limit_positions"))
                else {
                    continue;
                };
                let (a, b) = (point(u)?, point(v)?);
                let shared = if at_start {
                    samples.first()?
                } else {
                    samples.last()?
                };
                let p = Precision::DEFAULT.linear();
                let tip = if shared.distance(a) <= p {
                    b
                } else if shared.distance(b) <= p {
                    a
                } else {
                    continue;
                };
                if at_start {
                    samples.insert(0, tip)
                } else {
                    samples.push(tip)
                }
            }
            let samples = spun_plane_section(nodes, curve, &samples).unwrap_or(samples);
            chart(samples, ends)
        }
        134 => chart(
            sampled(&spline(nodes, curve, 3)?, range, wraps(nodes, curve), fine),
            ends,
        ),
        _ => None,
    }
}

// The flag reverses the carrier samples into positive edge order. Even if
// only one tolerant fin has a supported pcurve, both sides use this one path.
fn edge_samples(
    nodes: &Nodes,
    e: &RawNode,
    fine: bool,
    traces: &FinTraces<'_>,
) -> Option<(Vec<Point3>, bool)> {
    let fin = link(nodes, e, "fin_ref")?;
    // A tolerant edge may have only per-fin parameter curves. Either
    // adjacent surface can supply the samples if its mate is unsupported.
    link(nodes, e, "curve_ref")
        .and_then(|c| polyline(nodes, fin, c, fine).map(|p| (p, negative(c))))
        .or_else(|| {
            let mut sides = [Some(fin), link(nodes, fin, "radial_fin")];
            if fine {
                // Prefer the planar face's own parameter curve for a thin
                // region bounded by two individually tolerant edges.
                sides.sort_by_key(|f| {
                    !f.and_then(|f| link(nodes, f, "loop_ref"))
                        .and_then(|lp| link(nodes, lp, "face_ref"))
                        .and_then(|face| link(nodes, face, "surface_ref"))
                        .is_some_and(|s| s.node_type == 50)
                });
            }
            sides.into_iter().flatten().find_map(|f| {
                let c = link(nodes, f, "curve_ref")?;
                // Fin-local curves follow the selected fin. Vertex-bearing
                // paths were already ordered by polyline using the two
                // endpoint records. A free ring has no such anchor.
                let free_ring = matches!(field(f, "end_vertex")?, [V::PointerIndex(0)]);
                polyline(nodes, f, c, fine).map(|p| (p, negative(c) != (free_ring && negative(f))))
            })
        })
        .or_else(|| {
            // Both fin-local paths failed. The importer can still lift the
            // pair on procedural supports in positive edge order.
            if !matches!(field(e, "curve_ref")?, [V::PointerIndex(0)]) {
                return None;
            }
            link(nodes, fin, "curve_ref")?;
            link(nodes, link(nodes, fin, "radial_fin")?, "curve_ref")?;
            Some((traces.samples(e.index, fine)?, false))
        })
}

/// Display samples from a transmitted part. This type carries no validity
/// certificate and cannot be passed to modelling operations.
#[derive(Debug, Default)]
pub struct WirePreview {
    /// Consecutive XYZ triples in the original model units.
    pub positions: Vec<f64>,
    /// Consecutive pairs of point indices. Each pair is an independent segment.
    pub lines: Vec<usize>,
    /// Number of body records in the stream.
    pub bodies: usize,
    /// Internal transmit key from the original header.
    pub schema: String,
    /// Number of edge records whose trimmed geometry was unavailable.
    pub missing: usize,
}
impl WirePreview {
    fn add(&mut self, pts: &[Point3]) -> bool {
        if pts.len() < 2 || !pts.iter().all(|p| p.is_finite()) {
            return false;
        }
        let base = self.positions.len() / 3;
        for (i, p) in pts.iter().enumerate() {
            self.positions.extend([p.x, p.y, p.z]);
            if i > 0 {
                self.lines.extend([base + i - 1, base + i])
            }
        }
        true
    }

    fn edge(&mut self, nodes: &Nodes, e: &RawNode, traces: &FinTraces<'_>) -> Option<()> {
        let (samples, _) = edge_samples(nodes, e, false, traces)?;
        self.add(&samples).then_some(())
    }
    // A complete sphere or torus can have no boundary edges. Draw a sparse
    // parameter grid only for these loop-free faces.
    fn untrimmed(&mut self, s: &RawNode) -> Option<()> {
        let f = frame(s, "center", "axis")?;
        match s.node_type {
            53 => {
                let r = scalar(s, "radius")?;
                for i in 0..6 {
                    let (a, b) = (TAU * i as f64 / 12.).sin_cos();
                    let normal = f.x() * b + f.y() * a;
                    let ring = Frame::new(f.origin(), normal, f.z(), &Precision::DEFAULT).ok()?;
                    self.add(&arc(ring, r, r, None, false));
                }
                self.add(&arc(f, r, r, None, false));
            }
            54 => {
                let major = scalar(s, "major_radius")?;
                let minor = scalar(s, "minor_radius")?;
                for i in 0..12 {
                    let (a, b) = (TAU * i as f64 / 12.).sin_cos();
                    let axis = f.x() * b + f.y() * a;
                    let ring = Frame::new(
                        f.origin() + axis * major,
                        axis.cross(f.z()),
                        axis,
                        &Precision::DEFAULT,
                    )
                    .ok()?;
                    self.add(&arc(ring, minor, minor, None, false));
                }
                for r in [major + minor, major - minor] {
                    self.add(&arc(f, r, r, None, false));
                }
            }
            _ => return None,
        }
        Some(())
    }
}

fn read_document(input: &[u8]) -> gensolid_core::Result<parasolid_core::XtDocument> {
    let provider = base().map_err(parser_error)?;
    let header =
        parasolid_core::inspect_xt(input, InspectionLimits::default()).map_err(parser_error)?;
    let key = SchemaKey::parse(&header.schema_key).map_err(parser_error)?;
    if !provider.supports_schema_key(&key) {
        return Err(Error::unimplemented(format!(
            "Unsupported XT preview schema {}",
            key.raw()
        )));
    }
    parse_xt(input, &provider, DocumentLimits::default()).map_err(parser_error)
}

/// Decode text XT for wireframe display with the Onshape preview provider.
///
/// The preview accepts the AutoMate and ABC transmit keys only. It samples
/// analytic and spline curves and uses the transmitted chart for intersection
/// curves. Closed, loop-free spheres and tori use surface isoparameters.
/// Unsupported edges are omitted and counted in [`WirePreview::missing`].
/// A file with no drawable geometry returns an error. Use [`crate::read_bytes`]
/// to construct a checked kernel model.
pub fn read_wire_preview(input: &[u8]) -> gensolid_core::Result<WirePreview> {
    let doc = read_document(input)?;
    let traces = FinTraces::new(input);
    let mut wire = WirePreview {
        bodies: doc.nodes.iter().filter(|n| n.node_type == 12).count(),
        schema: doc.header.schema_key,
        ..WirePreview::default()
    };
    let nodes: Nodes = doc.nodes.iter().map(|n| (n.index, n)).collect();
    for e in &doc.nodes {
        if e.node_type == 16 && wire.edge(&nodes, e, &traces).is_none() {
            wire.missing += 1;
        }
        if e.node_type == 14
            && link(&nodes, e, "loop_head").is_none()
            && let Some(surface) = link(&nodes, e, "surface_ref")
        {
            wire.untrimmed(surface);
        }
        if wire.positions.len() > 6_000_000 {
            return Err(Error::new(
                ErrorCode::CapacityExceeded,
                "XT preview exceeds vertex budget",
            ));
        }
    }
    if wire.lines.is_empty() {
        return Err(Error::unimplemented(
            "No drawable XT edges or untrimmed closed surfaces",
        ));
    }

    Ok(wire)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_math::Vec3;
    use proptest::prelude::*;

    #[test]
    fn allowlist_checks_entire_schema_key() -> Result<(), Box<dyn std::error::Error>> {
        let provider = base()?;
        assert!(provider.supports_schema_key(&SchemaKey::parse("SCH_3200170_32001_13006")?));
        assert!(!provider.supports_schema_key(&SchemaKey::parse("SCH_3200171_32001_13006")?));
        Ok(())
    }

    #[test]
    fn decodes_real_corpus_part_and_rejects_truncation() -> gensolid_core::Result<()> {
        let xt = include_bytes!("../../../corpus/abc-smoke/Part Studio 1 - Part 3.x_t");
        let wire = read_wire_preview(xt)?;
        assert_eq!(wire.schema, crate::schema::ABC_KEY);
        assert_eq!((wire.bodies, wire.missing), (1, 0));
        assert!(!wire.lines.is_empty());
        assert!(wire.positions.len().is_multiple_of(3));
        assert!(wire.positions.iter().all(|v| v.is_finite()));
        assert!(wire.lines.len().is_multiple_of(2));
        assert!(wire.lines.iter().all(|i| *i < wire.positions.len() / 3));
        assert!(read_wire_preview(&xt[..xt.len() / 2]).is_err());
        Ok(())
    }

    #[test]
    fn tiny_chart_trim_preserves_a_corner() {
        let a = Point3::ORIGIN;
        let b = a + Vec3::X;
        let c = b + Vec3::Y;
        let p = b - Vec3::X * 0.1;
        let q = b + Vec3::Y * 0.1;
        assert_eq!(chart(vec![a, b, c], Some((p, q))), Some(vec![p, b, q]));
        assert_eq!(chart(vec![a, b, c], Some((q, p))), Some(vec![q, b, p]));
    }

    #[test]
    fn lines_do_not_join_unrelated_edges() {
        let mut wire = WirePreview::default();
        let a = Point3::ORIGIN;
        assert!(wire.add(&[a, a + Vec3::X]));
        assert!(wire.add(&[a + Vec3::Y, a + Vec3::Z]));
        assert_eq!(wire.lines, vec![0, 1, 2, 3]);
        assert!(!wire.add(&[a, Point3::new(f64::NAN, 0., 0.)]));
        assert_eq!(wire.positions.len(), 12);
    }

    #[test]
    fn clipped_chart_crosses_the_seam_only_when_closed() {
        let (a, b, c, d) = (
            Point3::ORIGIN,
            Point3::ORIGIN + Vec3::X,
            Point3::ORIGIN + Vec3::X + Vec3::Y,
            Point3::ORIGIN + Vec3::Y,
        );
        assert_eq!(
            chart(vec![a, b, c, d, a], Some((d, b))),
            Some(vec![d, a, b])
        );
        assert_eq!(chart(vec![a, b, c, d], Some((d, b))), Some(vec![d, c, b]));
    }

    #[test]
    fn closed_spline_trim_wraps_instead_of_collapsing() -> gensolid_core::Result<()> {
        let a = Point3::ORIGIN;
        let c = BCurve::new(1, vec![0., 0., 0.5, 1., 1.], vec![a, a + Vec3::X, a], None)?;
        let line = sampled(&c, Some((0.75, 1.25)), true, false);
        assert!(
            line.last()
                .is_some_and(|p| p.distance(c.eval(0.25).point) <= Precision::DEFAULT.linear())
        );
        assert!(line[line.len() / 2].distance(a) <= Precision::DEFAULT.linear());
        Ok(())
    }

    proptest! {
        #[test]
        fn ellipse_sampling_follows_directed_arc(
            rx in 0.01..4.0, ry in 0.01..4.0, start in -TAU..TAU, sweep in 0.01..TAU-0.01,
            x in -3.0..3.0, y in -3.0..3.0, z in -3.0..3.0
        ){
            let p=Precision::DEFAULT;
            let f=Frame::from_axis(Point3::new(x,y,z),Vec3::new(y,x,1.),&p)?;
            let sample=|t:f64| f.origin()+f.x()*(rx*t.cos())+f.y()*(ry*t.sin());
            let line=arc(f,rx,ry,Some((sample(start),sample(start+sweep))),false);
            for (i,pt) in line.iter().enumerate(){
                let t=start+sweep*i as f64/(line.len()-1) as f64;
                prop_assert!(pt.distance(sample(t))<=p.linear());
            }
        }
    }
}
