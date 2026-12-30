//! Source-indexed face boundaries for display. This reader never constructs a
//! kernel body, changes topology, or certifies the source's geometric validity.
use super::surface::{self, SurfaceHint};
use super::{FinTraces, Nodes, V, edge_samples, field, link, negative, read_document, xyz};
use gensolid_core::{Error, ErrorCode, Precision, Result};
use gensolid_math::Point3;
use parasolid_core::RawNode;
use std::collections::{HashMap, HashSet};

/// Indexed samples of the original vertices and edges, shared across all faces.
#[derive(Debug)]
pub struct FacePreview {
    /// XYZ points in source units, including isolated vertices.
    pub points: Vec<Point3>,
    /// Consecutive pairs of indices. Each edge is represented only once.
    pub lines: Vec<usize>,
    /// Face records in stream order.
    pub faces: Vec<FaceBoundary>,
    /// Number of transmitted body records.
    pub bodies: usize,
    /// Complete source transmit key.
    pub schema: String,
}

/// The source loop ordering is preserved, including the direction of each fin.
#[derive(Debug)]
pub struct FaceBoundary {
    /// Transmit node index.
    pub id: u32,
    /// Unoriented supporting surface for display.
    pub surface: SurfaceHint,
    /// Cyclic point indices, with no repeated end index. A single index denotes
    /// a point loop. An empty list of loops denotes an untrimmed face.
    pub loops: Vec<Vec<usize>>,
    /// The face normal opposes the surface's natural du × dv.
    pub reversed: bool,
}

fn pointer(node: &RawNode, key: &str) -> Result<u32> {
    match field(node, key) {
        Some([V::PointerIndex(i)]) => Ok(*i),
        _ => Err(Error::parse(format!(
            "XT node {} lacks {key} reference",
            node.index
        ))),
    }
}

fn node<'a>(nodes: &Nodes<'a>, id: u32, kind: u16) -> Result<&'a RawNode> {
    nodes
        .get(&id)
        .copied()
        .filter(|n| n.node_type == kind)
        .ok_or_else(|| Error::parse(format!("XT node {id} missing or not type {kind}")))
}

fn vertex_id(indices: &HashMap<u32, usize>, id: u32) -> Result<usize> {
    indices
        .get(&id)
        .copied()
        .ok_or_else(|| Error::parse(format!("missing XT vertex {id}")))
}

fn capacity() -> Error {
    Error::new(
        ErrorCode::CapacityExceeded,
        "XT face preview exceeds display budget",
    )
}

const MAX_POINTS: usize = 2_000_000;

/// A spline patch can be trimmed to a thin strip between one of its
/// isoparameters and a plane cut. Independent chord stations on the two
/// curves can invert a triangle even when both endpoint pairs are correct.
/// Use the transmitted pcurve to sample the profile and solve the plane
/// equation at each of those same abscissas on the other edge.
fn strip_samples(nodes: &Nodes, face: &RawNode) -> Option<[(u32, Vec<Point3>); 2]> {
    use super::{frame, patch, sampled, scalar, spline};
    let surface = link(nodes, face, "surface_ref")?;
    if surface.node_type != 124 {
        return None;
    }
    let lp = link(nodes, face, "loop_head")?;
    if !matches!(field(lp, "next_loop")?, [V::PointerIndex(0)]) {
        return None;
    }
    let f = link(nodes, lp, "fin_ref")?;
    let g = link(nodes, f, "forward_fin")?;
    if f.index == g.index || link(nodes, g, "forward_fin")?.index != f.index {
        return None;
    }
    let (iso, cut) = if link(nodes, f, "curve_ref").is_some() {
        (f, g)
    } else {
        (g, f)
    };
    let iso_edge = link(nodes, iso, "edge_ref")?;
    let cut_edge = link(nodes, cut, "edge_ref")?;
    if iso_edge.index == cut_edge.index
        || !matches!(field(iso_edge, "curve_ref")?, [V::PointerIndex(0)])
    {
        return None;
    }
    let trim = link(nodes, iso, "curve_ref")?;
    let sp = link(nodes, trim, "basis_curve")?;
    let other = link(nodes, cut_edge, "curve_ref")?;
    let section = link(nodes, other, "basis_curve")?;
    if sp.node_type != 137
        || section.node_type != 38
        || link(nodes, sp, "surface_ref")?.index != surface.index
    {
        return None;
    }
    let [V::PointerIndex(i), V::PointerIndex(j)] = field(section, "supporting_surfaces")? else {
        return None;
    };
    let plane = nodes.get(if *i == surface.index {
        j
    } else if *j == surface.index {
        i
    } else {
        return None;
    })?;
    if plane.node_type != 50 {
        return None;
    }
    let plane = frame(plane, "origin", "normal")?;
    let p = Precision::DEFAULT;
    let uv = spline(nodes, link(nodes, sp, "parameter_curve")?, 2)?;
    let fixed = uv.points().first()?.y;

    let trim_range = (
        scalar(trim, "start_parameter")?,
        scalar(trim, "end_parameter")?,
    );
    let stations = sampled(&uv, Some(trim_range), false, false);
    let geom = patch(nodes, surface)?;
    let (mut profile, mut intersection) = plane_cut_stations(&geom, plane, fixed, &stations)?;
    // The two fins traverse opposite sides of the strip. Require both
    // samples to belong to the original endpoint tolerance balls before
    // using this branch of the intersection.
    let fits = |fin: &RawNode, a: &Point3, b: &Point3| -> Option<bool> {
        let vertex = link(nodes, fin, "end_vertex")?;
        let center = xyz(link(nodes, vertex, "point_ref")?, "position")?;
        let radius = scalar(vertex, "precision")
            .unwrap_or(p.default_local())
            .max(p.linear());
        Some(center.distance(*a).max(center.distance(*b)) <= radius)
    };
    if !fits(cut, profile.first()?, intersection.first()?)?
        || !fits(iso, profile.last()?, intersection.last()?)?
    {
        return None;
    }
    if negative(iso) {
        profile.reverse();
    }
    if !negative(cut) {
        intersection.reverse();
    }
    Some([(iso_edge.index, profile), (cut_edge.index, intersection)])
}

fn plane_cut_stations(
    geom: &gensolid_geom::BSurface,
    plane: gensolid_math::Frame,
    fixed: f64,
    stations: &[Point3],
) -> Option<(Vec<Point3>, Vec<Point3>)> {
    let p = Precision::DEFAULT;
    let (ur, vr) = geom.ranges();
    let mut profile = Vec::new();
    let mut intersection = Vec::new();
    for t in stations {
        if !(ur.lo..=ur.hi).contains(&t.x) {
            return None;
        }
        let mut v = t.y;
        let mut d = geom.eval(t.x, v);
        // UV coordinates can be in arbitrary units. Test constancy in 3D.
        if geom.eval(t.x, fixed).point.distance(d.point) > p.solver() {
            return None;
        }
        profile.push(d.point);
        for _ in 0..8 {
            let distance = (d.point - plane.origin()).dot(plane.z());
            if distance.abs() <= p.solver() {
                break;
            }
            let slope = d.dv.dot(plane.z());
            if slope.abs() <= p.solver() {
                return None;
            }
            v -= distance / slope;
            if !(vr.lo..=vr.hi).contains(&v) {
                return None;
            }
            d = geom.eval(t.x, v);
        }
        if !d.point.is_finite() || (d.point - plane.origin()).dot(plane.z()).abs() > p.solver() {
            return None;
        }
        intersection.push(d.point);
    }
    Some((profile, intersection))
}

/// A three-fin blend can taper to a point where its two rolling contacts
/// meet. Long chords in either trim can then cross the other support.
/// Refine only a transmitted contact of this same blend and spline wall.
fn spline_contact(nodes: &Nodes, edge: &RawNode, samples: &[Point3]) -> Option<Vec<Point3>> {
    let trim = link(nodes, edge, "curve_ref")?;
    let section = link(nodes, trim, "basis_curve")?;
    if trim.node_type != 133 || section.node_type != 38 {
        return None;
    }
    let [V::PointerIndex(i), V::PointerIndex(j)] = field(section, "supporting_surfaces")? else {
        return None;
    };
    let (a, b) = (*nodes.get(i)?, *nodes.get(j)?);
    let (support, wall) = match (a.node_type, b.node_type) {
        (124, 59) => (a, b),
        (59, 124) => (b, a),
        _ => return None,
    };
    let blend = link(nodes, wall, "blend_surface")?;
    if !matches!(field(blend, "blend_kind")?, [V::Character(b'R')]) {
        return None;
    }
    let [V::PointerIndex(i), V::PointerIndex(j)] = field(blend, "support_surfaces")? else {
        return None;
    };
    if nodes.get(i)?.node_type != 124 || nodes.get(j)?.node_type != 124 {
        return None;
    }
    let side = [*i, *j].iter().position(|id| *id == support.index)?;
    let first = link(nodes, edge, "fin_ref")?;
    let fin = [first, link(nodes, first, "radial_fin")?]
        .into_iter()
        .find(|f| {
            link(nodes, f, "loop_ref")
                .and_then(|l| link(nodes, l, "face_ref"))
                .and_then(|face| link(nodes, face, "surface_ref"))
                .is_some_and(|s| s.index == blend.index)
        })?;
    let next = link(nodes, fin, "forward_fin")?;
    let last = link(nodes, next, "forward_fin")?;
    if next.index == fin.index || link(nodes, last, "forward_fin")?.index != fin.index {
        return None;
    }
    surface::contact_path(nodes, blend, side, samples)
}

/// A rolling sphere between a plane and a parallel elliptic edge leaves
/// a planar contact curve. In each normal section its center, the ellipse
/// point and the point projected to the plane form a right triangle.
/// Recover the outward offset only if every XT sample verifies that branch.
fn elliptic_contact(nodes: &Nodes, edge: &RawNode, samples: &[Point3]) -> Option<Vec<Point3>> {
    use super::{frame, scalar};
    use gensolid_geom::Ellipse;
    let c = link(nodes, edge, "curve_ref")?;
    let [V::PointerIndex(i), V::PointerIndex(j)] = field(c, "supporting_surfaces")? else {
        return None;
    };
    let (a, b) = (*nodes.get(i)?, *nodes.get(j)?);
    let (plane, boundary) = match (a.node_type, b.node_type) {
        (50, 59) => (a, b),
        (59, 50) => (b, a),
        _ => return None,
    };
    let blend = link(nodes, boundary, "blend_surface")?;
    if !matches!(field(blend, "blend_kind")?, [V::Character(b'E')]) {
        return None;
    }
    let [V::PointerIndex(i), V::PointerIndex(j)] = field(blend, "support_surfaces")? else {
        return None;
    };
    let support = nodes.get(if *i == plane.index {
        j
    } else if *j == plane.index {
        i
    } else {
        return None;
    })?;
    let p = Precision::DEFAULT;
    let [V::Double(Some(r0)), V::Double(Some(r1))] = field(support, "offsets")? else {
        return None;
    };
    if r0.abs().max(r1.abs()) > p.linear() {
        return None;
    }
    let q = link(nodes, support, "spine_curve")?;
    if q.node_type != 32 {
        return None;
    }
    let f = frame(q, "center", "normal")?;
    let cut = frame(plane, "origin", "normal")?;
    if f.z().cross(cut.z()).length() > p.angular() {
        return None;
    }
    let [V::Double(Some(a)), V::Double(Some(b))] = field(blend, "offsets")? else {
        return None;
    };
    let r = a.abs();
    if (r - b.abs()).abs() > p.linear() {
        return None;
    }
    let ellipse = Ellipse::new(
        f,
        scalar(q, "major_radius")?,
        scalar(q, "minor_radius")?,
        &p,
    )
    .ok()?;
    offset_stations(ellipse, cut, r, samples)
}

fn offset_stations(
    ellipse: gensolid_geom::Ellipse,
    cut: gensolid_math::Frame,
    r: f64,
    samples: &[Point3],
) -> Option<Vec<Point3>> {
    use gensolid_geom::{Curve, GeomStore};
    let f = ellipse.frame();
    let p = Precision::DEFAULT;
    let height = (f.origin() - cut.origin()).dot(cut.z());
    let offset = (r * r - (r - height.abs()).powi(2)).sqrt();
    if !offset.is_finite() || offset <= p.linear() {
        return None;
    }
    let mut store = GeomStore::new();
    let id = store.add_curve(Curve::Ellipse(ellipse)).ok()?;
    let eval = |t| {
        let pt = ellipse.eval(t);
        let outward = pt.d1.cross(f.z()).normalized(p.solver())?;
        Some(pt.point - cut.z() * height + outward * offset)
    };
    let param = |point: Point3| {
        let t = store.project_to_curve(id, point, &p).ok()?.param;
        (point.distance(eval(t)?) <= p.linear()).then_some(t)
    };
    let mut out = vec![*samples.first()?];
    let mut t = param(*samples.first()?)?;
    let sag = (r * p.linear()).sqrt();
    for pair in samples.windows(2) {
        let next = param(pair[1])?;
        let delta = next - t;
        let end = next - std::f64::consts::TAU * (delta / std::f64::consts::TAU).round();
        let mut stack = vec![(t, pair[0], end, pair[1])];
        while let Some((start, a, stop, b)) = stack.pop() {
            if out.len() + stack.len() > 4096 {
                return None;
            }
            let mid = start.midpoint(stop);
            let q = eval(mid)?;
            if q.distance(a + (b - a) * 0.5) > sag {
                stack.push((mid, q, stop, b));
                stack.push((start, a, mid, q));
            } else {
                out.push(b);
            }
        }
        t = next;
    }
    Some(out)
}

/// Every edge has a positive path, including both endpoints. In a vertex-free
/// ring the first *sample* is the seam index shared by its two sides.
fn edge_path(
    nodes: &Nodes,
    edge: &RawNode,
    indices: &HashMap<u32, usize>,
    points: &mut Vec<Point3>,
    fine: bool,
    coordinated: Option<&Vec<Point3>>,
    traces: &FinTraces<'_>,
) -> Result<Vec<usize>> {
    let fin = node(nodes, pointer(edge, "fin_ref")?, 17)?;
    let mate = node(nodes, pointer(fin, "radial_fin")?, 17)?;
    if pointer(fin, "edge_ref")? != edge.index || pointer(mate, "edge_ref")? != edge.index {
        return Err(Error::parse(format!(
            "invalid XT edge {} radial fins",
            edge.index
        )));
    }
    let (mut a, mut b) = (pointer(mate, "end_vertex")?, pointer(fin, "end_vertex")?);
    if negative(fin) {
        std::mem::swap(&mut a, &mut b);
    }
    let (mut samples, reverse) = coordinated
        .cloned()
        .map(|q| (q, false))
        .or_else(|| edge_samples(nodes, edge, fine, traces))
        .ok_or_else(|| {
            Error::unimplemented(format!("XT edge {} has no supported trim", edge.index))
        })?;
    if samples.len() < 2 || !samples.iter().all(|p| p.is_finite()) {
        return Err(Error::parse(format!(
            "invalid XT edge {} samples",
            edge.index
        )));
    }
    if reverse {
        samples.reverse();
    }
    if let Some(contact) =
        elliptic_contact(nodes, edge, &samples).or_else(|| spline_contact(nodes, edge, &samples))
    {
        samples = contact;
    }
    if points.len().saturating_add(samples.len()) > MAX_POINTS {
        return Err(capacity());
    }
    let (start, end) = match (a, b) {
        (0, 0) => {
            let seam = points.len();
            points.push(samples[0]);
            (seam, seam)
        }
        (0, _) | (_, 0) => {
            return Err(Error::parse(format!(
                "XT edge {} has only one vertex",
                edge.index
            )));
        }
        _ => (vertex_id(indices, a)?, vertex_id(indices, b)?),
    };
    let mut path = Vec::with_capacity(samples.len());
    path.push(start);
    // Only suppress coincident display samples within this edge. Never
    // identify distinct source vertices based on geometric distance.
    // A tolerant vertex may already cover a neighbouring chart sample,
    // e.g. when clipping the first span of a helical intersection.
    let chart = link(nodes, edge, "curve_ref")
        .map(|c| link(nodes, c, "basis_curve").unwrap_or(c))
        .is_some_and(|c| c.node_type == 38);
    let tolerance = |id| {
        nodes
            .get(&id)
            .and_then(|v| super::scalar(v, "precision"))
            .and_then(|t| gensolid_core::Tolerance::new(t, &Precision::DEFAULT).ok())
            .map_or(Precision::DEFAULT.solver(), |t| t.value())
    };
    let mut prev = points[start];
    let last = points[end];
    for (i, &pt) in samples[1..samples.len() - 1].iter().enumerate() {
        if chart
            && samples.len() > 3
            && ((i == 0 && pt.distance(points[start]) <= tolerance(a))
                || (i + 3 == samples.len() && pt.distance(last) <= tolerance(b)))
        {
            continue;
        }
        if pt.distance(prev) <= Precision::DEFAULT.solver()
            || pt.distance(last) <= Precision::DEFAULT.solver()
        {
            continue;
        }
        path.push(points.len());
        points.push(pt);
        prev = pt;
    }
    path.push(end);
    Ok(path)
}

fn boundary(
    nodes: &Nodes,
    lp: &RawNode,
    edges: &HashMap<u32, Vec<usize>>,
    vertices: &HashMap<u32, usize>,
    seen: &mut HashSet<u32>,
    budget: &mut usize,
) -> Result<Vec<usize>> {
    let first = pointer(lp, "fin_ref")?;
    let mut id = first;
    let mut ring = Vec::new();
    loop {
        let fin = node(nodes, id, 17)?;
        if !seen.insert(id) || pointer(fin, "loop_ref")? != lp.index {
            return Err(Error::parse(format!(
                "XT loop {} invalid fin {id}",
                lp.index
            )));
        }
        let next = pointer(fin, "forward_fin")?;
        if pointer(node(nodes, next, 17)?, "backward_fin")? != id {
            return Err(Error::parse(format!("XT broken fin ring at {id}")));
        }
        let edge = pointer(fin, "edge_ref")?;
        let tip = pointer(fin, "end_vertex")?;
        if edge == 0 && first == id && next == first {
            return Ok(vec![vertex_id(vertices, tip)?]);
        }
        let path = edges
            .get(&edge)
            .ok_or_else(|| Error::parse(format!("XT fin {id} lacks edge {edge}")))?;
        *budget = budget.checked_sub(path.len()).ok_or_else(capacity)?;
        let mut ordered = path.iter().copied();
        let reverse = negative(fin);
        let start = if reverse {
            ordered.next_back()
        } else {
            ordered.next()
        };
        if ring.is_empty() {
            ring.extend(start);
        } else if ring.last().copied() != start {
            return Err(Error::parse(format!(
                "XT loop {} fails to join at fin {id}",
                lp.index
            )));
        }
        if reverse {
            ring.extend(ordered.rev())
        } else {
            ring.extend(ordered)
        }
        if tip != 0 && ring.last().copied() != Some(vertex_id(vertices, tip)?) {
            return Err(Error::parse(format!(
                "XT fin {id} has inconsistent endpoint"
            )));
        }
        if next == first {
            break;
        }
        id = next;
    }
    if ring.len() < 2 || ring.first() != ring.last() {
        return Err(Error::parse(format!("XT loop {} is open", lp.index)));
    }
    ring.pop();
    Ok(ring)
}

// Detect intersecting *display chords* in the plane's local frame. This
// only requests more samples. No vertex, edge, or face is merged or split.
fn coarse_edges(
    nodes: &Nodes,
    points: &[Point3],
    edges: &HashMap<u32, Vec<usize>>,
) -> HashSet<u32> {
    use gensolid_math::{Point2, Sign, orient2d};
    let mut planes: HashMap<u32, Vec<_>> = HashMap::new();
    for (&id, path) in edges {
        let Some(fin) = nodes.get(&id).and_then(|e| link(nodes, e, "fin_ref")) else {
            continue;
        };
        for f in [Some(fin), link(nodes, fin, "radial_fin")]
            .into_iter()
            .flatten()
        {
            let Some(face) = link(nodes, f, "loop_ref").and_then(|lp| link(nodes, lp, "face_ref"))
            else {
                continue;
            };
            let Some(s) = link(nodes, face, "surface_ref").filter(|s| s.node_type == 50) else {
                continue;
            };
            let Some(frame) = super::frame(s, "origin", "normal") else {
                continue;
            };
            let project = |i: usize| {
                let p = frame.to_local(points[i]);
                Point2::new(p.x, p.y)
            };
            let spans = planes.entry(face.index).or_default();
            for pair in path.windows(2) {
                let (a, b) = (project(pair[0]), project(pair[1]));
                spans.push((a.x.min(b.x), a.x.max(b.x), id, a, b));
            }
        }
    }
    let opposite = |a, b, c, d| {
        matches!(
            (orient2d(a, b, c), orient2d(a, b, d)),
            (Some(Sign::Negative), Some(Sign::Positive))
                | (Some(Sign::Positive), Some(Sign::Negative))
        )
    };
    let mut refine = HashSet::new();
    for spans in planes.values_mut() {
        spans.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        for (i, &(_, end, id, a, b)) in spans.iter().enumerate() {
            for &(start, _, other, c, d) in &spans[i + 1..] {
                if start > end {
                    break;
                }
                if opposite(a, b, c, d) && opposite(c, d, a, b) {
                    refine.extend([id, other]);
                }
            }
        }
    }
    refine
}

/// Decode all raw XT faces into a shared display point pool. Each boundary
/// follows the original XT loop and fin chains. No proximity-based stitching
/// or implicit replacement of unsupported edges is performed.
pub fn read_faces(input: &[u8]) -> Result<FacePreview> {
    let doc = read_document(input)?;
    let traces = FinTraces::new(input);
    let nodes: Nodes = doc.nodes.iter().map(|n| (n.index, n)).collect();
    let mut points = Vec::new();
    let mut vertices = HashMap::new();
    for v in doc.nodes.iter().filter(|n| n.node_type == 18) {
        let p = link(&nodes, v, "point_ref")
            .and_then(|n| xyz(n, "position"))
            .ok_or_else(|| Error::parse(format!("missing XT position at vertex {}", v.index)))?;
        if points.len() >= MAX_POINTS {
            return Err(capacity());
        }
        vertices.insert(v.index, points.len());
        points.push(p);
    }
    let mut coordinated = HashMap::new();
    for face in doc.nodes.iter().filter(|n| n.node_type == 14) {
        if let Some(pair) = strip_samples(&nodes, face)
            && pair.iter().all(|(id, _)| !coordinated.contains_key(id))
        {
            coordinated.extend(pair);
        }
    }
    let mut edges = HashMap::new();
    let mut lines = Vec::new();
    let mut refine = HashSet::new();
    for pass in 0..2 {
        points.truncate(vertices.len());
        lines.clear();
        edges.clear();
        for edge in doc.nodes.iter().filter(|n| n.node_type == 16) {
            let path = edge_path(
                &nodes,
                edge,
                &vertices,
                &mut points,
                refine.contains(&edge.index),
                coordinated.get(&edge.index),
                &traces,
            )?;
            for pair in path.windows(2) {
                lines.extend_from_slice(pair);
            }
            edges.insert(edge.index, path);
        }
        if pass == 0 {
            refine = coarse_edges(&nodes, &points, &edges);
            if refine.is_empty() {
                break;
            }
        }
    }
    let mut faces = Vec::new();
    let mut seen_loops = HashSet::new();
    let mut seen_fins = HashSet::new();
    let mut budget = MAX_POINTS * 8;
    for face in doc.nodes.iter().filter(|n| n.node_type == 14) {
        let s = link(&nodes, face, "surface_ref")
            .ok_or_else(|| Error::parse(format!("XT face {} lacks a surface", face.index)))?;
        let mut loops = Vec::new();
        let mut id = pointer(face, "loop_head")?;
        while id != 0 {
            let lp = node(&nodes, id, 15)?;
            if !seen_loops.insert(id) || pointer(lp, "face_ref")? != face.index {
                return Err(Error::parse(format!(
                    "invalid XT loop {id} on face {}",
                    face.index
                )));
            }
            loops.push(boundary(
                &nodes,
                lp,
                &edges,
                &vertices,
                &mut seen_fins,
                &mut budget,
            )?);
            id = pointer(lp, "next_loop")?;
        }
        faces.push(FaceBoundary {
            id: face.index,
            surface: surface::decode(&nodes, s),
            loops,
            reversed: negative(face) != negative(s),
        });
    }
    Ok(FacePreview {
        points,
        lines,
        faces,
        bodies: doc.nodes.iter().filter(|n| n.node_type == 12).count(),
        schema: doc.header.schema_key,
    })
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn face_loops_share_both_directions_of_every_segment() -> Result<()> {
        let files: &[&[u8]] = &[
            include_bytes!("../../../../corpus/abc-smoke/Part Studio 1 - Part 1.x_t"),
            include_bytes!("../../../../corpus/abc-smoke/Part Studio 1 - Part 2.x_t"),
            include_bytes!("../../../../corpus/abc-smoke/Part Studio 1 - Part 3.x_t"),
        ];
        for input in files {
            let source = read_document(input)?;
            let preview = read_faces(input)?;
            let records = |kind| source.nodes.iter().filter(|n| n.node_type == kind).count();
            assert_eq!(preview.bodies, records(12));
            assert_eq!(preview.faces.len(), records(14));
            assert_eq!(
                preview.faces.iter().map(|f| f.loops.len()).sum::<usize>(),
                records(15)
            );
            let mut directed = HashMap::new();
            for edge in preview.lines.as_chunks::<2>().0 {
                let (i, j) = (edge[0], edge[1]);
                assert_ne!(i, j);
                assert!(preview.points[i].is_finite() && preview.points[j].is_finite());
                *directed.entry((i, j)).or_insert(0_i32) += 1;
                *directed.entry((j, i)).or_insert(0) += 1;
            }
            for face in &preview.faces {
                for ring in &face.loops {
                    assert!(!ring.is_empty());
                    if ring.len() == 1 {
                        continue;
                    }
                    assert_ne!(ring.first(), ring.last());
                    for (&i, &j) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                        *directed.entry((i, j)).or_insert(0) -= 1;
                    }
                }
            }
            assert!(directed.values().all(|count| *count == 0));
        }
        Ok(())
    }

    #[test]
    fn thin_spline_strip_uses_matching_stations() -> Result<()> {
        use gensolid_geom::BSurface;
        use gensolid_math::{Frame, Vec3};
        let p = Precision::DEFAULT;
        let width = 4. * p.linear();
        let knots = vec![0., 0., 1., 1.];
        let spline = BSurface::new(
            1,
            1,
            knots.clone(),
            knots,
            2,
            2,
            vec![
                Point3::ORIGIN,
                Point3::ORIGIN + Vec3::Y,
                Point3::ORIGIN + Vec3::X,
                Point3::ORIGIN + Vec3::X + Vec3::Y,
            ],
            None,
        )?;
        let plane = Frame::new(Point3::new(0., width, 0.), Vec3::Y, Vec3::X, &p)?;
        let uv = [
            Point3::new(0., 0., 0.),
            Point3::new(0.25, 0., 0.),
            Point3::new(1., 0., 0.),
        ];
        let (left, right) = plane_cut_stations(&spline, plane, 0., &uv)
            .ok_or_else(|| Error::parse("expected two curves"))?;
        assert_eq!((left.len(), right.len()), (uv.len(), uv.len()));
        for ((a, b), station) in left.into_iter().zip(right).zip(uv) {
            assert!(a.distance(station) <= p.solver());
            assert!(b.distance(station + Vec3::Y * width) <= p.solver());
        }
        assert!(plane_cut_stations(&spline, plane, 1., &uv).is_none());
        Ok(())
    }

    #[test]
    fn rolling_contact_follows_the_ellipse_offset_and_rejects_an_unrelated_chart() -> Result<()> {
        use gensolid_geom::{Curve, Ellipse, GeomStore};
        use gensolid_math::{Frame, Vec3};
        let p = Precision::DEFAULT;
        let frame = Frame::new(Point3::ORIGIN + Vec3::Z, Vec3::Z, Vec3::X, &p)?;
        let ellipse = Ellipse::new(frame, 2., 1., &p)?;
        let samples = [Point3::new(3., 0., 0.), Point3::new(0., 2., 0.)];
        let out = offset_stations(ellipse, Frame::WORLD, 1., &samples)
            .ok_or_else(|| Error::parse("expected an elliptic contact"))?;
        assert_eq!(out.first(), samples.first());
        assert_eq!(out.last(), samples.last());
        assert!(out.len() > samples.len());
        let mut store = GeomStore::new();
        let base = Ellipse::new(Frame::WORLD, 2., 1., &p)?;
        let id = store.add_curve(Curve::Ellipse(base))?;
        for pt in out {
            assert!(pt.z.abs() <= p.linear());
            assert!((store.project_to_curve(id, pt, &p)?.distance - 1.).abs() <= p.linear());
        }
        assert!(
            offset_stations(ellipse, Frame::WORLD, 1., &[samples[0], Point3::ORIGIN]).is_none()
        );
        Ok(())
    }

    #[test]
    fn anchored_closed_chart_rotates_the_transmitted_seam() {
        use gensolid_math::Vec3;
        let a = Point3::ORIGIN;
        let b = a + Vec3::X;
        let c = b + Vec3::Y;
        let d = a + Vec3::Y;
        let seam = b + Vec3::Y * 0.5;
        assert_eq!(
            super::super::chart(vec![a, b, c, d, a], Some((seam, seam))),
            Some(vec![seam, c, d, a, b, seam])
        );
    }
}
