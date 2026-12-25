//! Remove internal interfaces from a finite arrangement of convex planar cells,
//! plus general non-convex planar Booleans and non-manifold cellular Booleans.
use super::*;
use gensolid_geom::{Curve, Line, Surface};
use gensolid_topo::{
    Body, Edge, EdgeId, Face, FaceId, Fin, FinGeometry, Loop, Sense, ShellId, Vertex,
};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

const DEFAULT_CELL_BUDGET: usize = 512;
const NONCONVEX_CELL_BUDGET: usize = 4096;
const DEFAULT_VERTEX_BUDGET: usize = 4096;
const NONCONVEX_VERTEX_BUDGET: usize = 16_384;

fn split_cells(cells: Vec<Poly>, planes: &[Plane], p: &Precision) -> Result<Vec<Poly>> {
    split_cells_with_budget(cells, planes, p, DEFAULT_CELL_BUDGET)
}

fn split_cells_with_budget(
    mut cells: Vec<Poly>,
    planes: &[Plane],
    p: &Precision,
    budget: usize,
) -> Result<Vec<Poly>> {
    for &plane in planes {
        let reverse = opposite(plane, p)?;
        let mut next = Vec::new();
        for cell in cells {
            if let Some(a) = clip(&cell, plane, p)? {
                next.push(a);
            }
            if let Some(b) = clip(&cell, reverse, p)? {
                next.push(b);
            }
            if next.len() > budget {
                return Err(Error::unimplemented(
                    "planar arrangement cell budget exceeded",
                ));
            }
        }
        cells = next;
    }
    Ok(cells)
}

fn same_cycle(a: &[usize], b: &[usize]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    (0..b.len()).any(|shift| {
        a.iter()
            .enumerate()
            .all(|(i, &v)| v == b[(shift + b.len() - i) % b.len()])
    })
}

struct Use {
    cell: usize,
    plane: Plane,
    vertices: Vec<usize>,
}

fn conform(points: &[Point3], polygon: &[usize], p: &Precision) -> Result<Vec<usize>> {
    let mut out = Vec::new();
    for (i, &start) in polygon.iter().enumerate() {
        let end = polygon[(i + 1) % polygon.len()];
        let a = points[start];
        let b = points[end];
        let d = b - a;
        let length = d.length();
        let component = |b, a| Interval::point(b) - Interval::point(a);
        let edge = [
            component(b.x, a.x),
            component(b.y, a.y),
            component(b.z, a.z),
        ];
        let l2 = edge[0].sqr() + edge[1].sqr() + edge[2].sqr();
        if (l2 - Interval::point(p.linear()).sqr()).sign() != Some(Sign::Positive) {
            return Err(Error::degenerate("arrangement edge collapsed"));
        }
        let mut inside = Vec::new();
        for (k, &q) in points.iter().enumerate() {
            if k == start || k == end {
                continue;
            }
            let delta = [
                Interval::point(q.x) - Interval::point(a.x),
                Interval::point(q.y) - Interval::point(a.y),
                Interval::point(q.z) - Interval::point(a.z),
            ];
            let product =
                |x: [Interval; 3], y: [Interval; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
            let projection = product(delta, edge);
            if (projection - Interval::point(p.linear() * length)).sign() != Some(Sign::Positive)
                || (l2 - projection - Interval::point(p.linear() * length)).sign()
                    != Some(Sign::Positive)
            {
                continue;
            }
            let cross = [
                delta[1] * edge[2] - delta[2] * edge[1],
                delta[2] * edge[0] - delta[0] * edge[2],
                delta[0] * edge[1] - delta[1] * edge[0],
            ];
            let separation = product(cross, cross) - Interval::point(p.default_local()).sqr() * l2;
            match separation.sign() {
                Some(Sign::Negative | Sign::Zero) => inside.push((projection, k)),
                Some(Sign::Positive) => (),
                None => {
                    return Err(Error::unimplemented(
                        "arrangement edge incidence unresolved",
                    ));
                }
            }
        }
        // Sorting proposes an order; disjoint interval projections must certify
        // every neighboring pair before that order is used in the boundary loop.
        inside.sort_by(|a, b| a.0.lo().total_cmp(&b.0.lo()));
        for pair in inside.windows(2) {
            if (pair[1].0 - pair[0].0).sign() != Some(Sign::Positive) {
                return Err(Error::unimplemented("arrangement vertex order unresolved"));
            }
        }
        out.push(start);
        out.extend(inside.into_iter().map(|(_, k)| k));
    }
    Ok(out)
}

fn components(adjacency: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut seen = BTreeSet::new();
    let mut groups = Vec::new();
    for root in 0..adjacency.len() {
        if seen.contains(&root) {
            continue;
        }
        let mut work = vec![root];
        let mut group = Vec::new();
        seen.insert(root);
        while let Some(i) = work.pop() {
            group.push(i);
            for &j in &adjacency[i] {
                if seen.insert(j) {
                    work.push(j);
                }
            }
        }
        groups.push(group);
    }
    groups
}

fn volume_sign(faces: &[&Use], points: &[Point3]) -> Result<Sign> {
    let origin = points[faces[0].vertices[0]];
    let vector = |p: Point3| {
        [
            Interval::point(p.x) - Interval::point(origin.x),
            Interval::point(p.y) - Interval::point(origin.y),
            Interval::point(p.z) - Interval::point(origin.z),
        ]
    };
    let mut volume = Interval::point(0.0);
    for f in faces {
        let a = vector(points[f.vertices[0]]);
        for i in 1..f.vertices.len() - 1 {
            let b = vector(points[f.vertices[i]]);
            let c = vector(points[f.vertices[i + 1]]);
            volume = volume
                + a[0] * (b[1] * c[2] - b[2] * c[1])
                + a[1] * (b[2] * c[0] - b[0] * c[2])
                + a[2] * (b[0] * c[1] - b[1] * c[0]);
        }
    }
    match volume.sign() {
        Some(Sign::Positive) => Ok(Sign::Positive),
        Some(Sign::Negative) => Ok(Sign::Negative),
        _ => Err(Error::unimplemented(
            "boundary shell orientation is not certified",
        )),
    }
}

fn make_face(f: &Use, points: &[Point3]) -> Result<boundary::BoundaryFace> {
    let frame = f.plane.frame();
    let mut edges = Vec::new();
    for (i, &a) in f.vertices.iter().enumerate() {
        let b = f.vertices[(i + 1) % f.vertices.len()];
        let u = frame.to_local(points[a]);
        let v = frame.to_local(points[b]);
        edges.push(boundary::BoundaryEdge {
            curve: boundary::line(points[a], points[b])?,
            uv: Some(boundary::line(
                Point3::new(u.x, u.y, 0.0),
                Point3::new(v.x, v.y, 0.0),
            )?),
        });
    }
    Ok(boundary::BoundaryFace {
        surface: Surface::Plane(f.plane),
        sense: Sense::Positive,
        edges,
    })
}

fn cavity_shells(
    m: &mut Model,
    body: BodyId,
    outer_faces: &[FaceId],
    cavities: &[Vec<FaceId>],
) -> Result<()> {
    let regions = m.body(body)?.regions.clone();
    let outer_front = m.region(regions[0])?.shells[0];
    let outer_back = m.region(regions[1])?.shells[0];
    let mut raw = m.raw();
    raw.shell_mut(outer_front)?.faces = outer_faces.to_vec();
    raw.shell_mut(outer_back)?.faces = outer_faces.to_vec();
    for faces in cavities {
        let region = raw.insert_region(Region {
            body,
            solid: false,
            shells: Vec::new(),
        })?;
        let front = raw.insert_shell(Shell {
            region,
            faces: faces.clone(),
            wire_edges: Vec::new(),
            acorn_vertices: Vec::new(),
        })?;
        let back = raw.insert_shell(Shell {
            region: regions[1],
            faces: faces.clone(),
            wire_edges: Vec::new(),
            acorn_vertices: Vec::new(),
        })?;
        raw.body_mut(body)?.regions.push(region);
        raw.region_mut(region)?.shells.push(front);
        raw.region_mut(regions[1])?.shells.push(back);
        for &face in faces {
            let f = raw.face_mut(face)?;
            f.front = Some(front);
            f.back = Some(back);
        }
    }
    Ok(())
}

fn fuse(m: &mut Model, cells: &[Poly]) -> Result<Vec<BodyId>> {
    fuse_with_budget(m, cells, DEFAULT_VERTEX_BUDGET)
}

fn fuse_with_budget(m: &mut Model, cells: &[Poly], vertex_budget: usize) -> Result<Vec<BodyId>> {
    if cells.is_empty() {
        return Ok(Vec::new());
    }
    let p = *m.precision();
    let mut points = Vec::new();
    let mut uses = Vec::new();
    for (cell, poly) in cells.iter().enumerate() {
        for face in &poly.faces {
            let mut vertices = Vec::new();
            for &q in &face.points {
                let mut found = None;
                for (i, &r) in points.iter().enumerate() {
                    if boundary::near(q, r, &p)? {
                        if found.is_some() {
                            return Err(Error::unimplemented("ambiguous arrangement vertex"));
                        }
                        found = Some(i);
                    }
                }
                vertices.push(match found {
                    Some(i) => i,
                    None => {
                        points.push(q);
                        points.len() - 1
                    }
                });
            }
            uses.push(Use {
                cell,
                plane: face.plane,
                vertices,
            });
        }
    }
    if points.len() > vertex_budget {
        return Err(Error::unimplemented("arrangement vertex budget exceeded"));
    }
    let mut facets: BTreeMap<Vec<usize>, Vec<usize>> = BTreeMap::new();
    for (i, f) in uses.iter_mut().enumerate() {
        f.vertices = conform(&points, &f.vertices, &p)?;
        let mut key = f.vertices.clone();
        key.sort_unstable();
        facets.entry(key).or_default().push(i);
    }
    let mut adjacency = vec![Vec::new(); cells.len()];
    let mut exterior = Vec::new();
    for indices in facets.values() {
        match indices.as_slice() {
            [a] => exterior.push(*a),
            [a, b] => {
                let a = &uses[*a];
                let b = &uses[*b];
                if a.cell == b.cell || !same_cycle(&a.vertices, &b.vertices) {
                    return Err(Error::unimplemented(
                        "arrangement interface orientation mismatch",
                    ));
                }
                adjacency[a.cell].push(b.cell);
                adjacency[b.cell].push(a.cell);
            }
            _ => return Err(Error::unimplemented("nonmanifold arrangement interface")),
        }
    }
    let mut results = Vec::new();
    for cells in components(&adjacency) {
        let faces: Vec<_> = exterior
            .iter()
            .map(|&i| &uses[i])
            .filter(|f| cells.contains(&f.cell))
            .collect();
        let mut edge_uses: BTreeMap<(usize, usize), Vec<(usize, bool)>> = BTreeMap::new();
        for (i, f) in faces.iter().enumerate() {
            for (k, &a) in f.vertices.iter().enumerate() {
                let b = f.vertices[(k + 1) % f.vertices.len()];
                edge_uses
                    .entry((a.min(b), a.max(b)))
                    .or_default()
                    .push((i, a < b));
            }
        }
        let mut neighbors = vec![Vec::new(); faces.len()];
        for uses in edge_uses.values() {
            let [(a, sa), (b, sb)] = uses.as_slice() else {
                return Err(Error::unimplemented(
                    "Boolean boundary is not a closed two-manifold",
                ));
            };
            if a == b || sa == sb {
                return Err(Error::unimplemented(
                    "Boolean boundary edge winding mismatch",
                ));
            }
            neighbors[*a].push(*b);
            neighbors[*b].push(*a);
        }
        let mut outer = None;
        let mut cavities = Vec::new();
        for group in components(&neighbors) {
            let shell = group.iter().map(|&i| faces[i]).collect::<Vec<_>>();
            if volume_sign(&shell, &points)? == Sign::Positive {
                if outer.is_some() {
                    return Err(Error::unimplemented(
                        "multiple outer shells in one material component",
                    ));
                }
                outer = Some(group);
            } else {
                cavities.push(group);
            }
        }
        let outer =
            outer.ok_or_else(|| Error::unimplemented("Boolean component has no outward shell"))?;
        let mut groups = vec![outer];
        groups.extend(cavities);
        let ordered = groups
            .iter()
            .flatten()
            .map(|&i| make_face(faces[i], &points))
            .collect::<Result<Vec<_>>>()?;
        let body = boundary::assemble(m, &ordered, true)?;
        let ids = m.body_faces(body)?;
        let mut offset = groups[0].len();
        let mut inner_ids = Vec::new();
        for group in &groups[1..] {
            inner_ids.push(ids[offset..offset + group.len()].to_vec());
            offset += group.len();
        }
        cavity_shells(m, body, &ids[..groups[0].len()], &inner_ids)?;
        body_check_complete(m, body)?;
        results.push(body);
    }
    Ok(results)
}

fn is_straight_edge_curve(curve: &Curve) -> bool {
    match curve {
        Curve::Line(_) => true,
        Curve::BCurve(c) => {
            c.degree() == 1
                && c.points().len() == 2
                && c.weights()
                    .is_none_or(|w| w.windows(2).all(|v| v[0].to_bits() == v[1].to_bits()))
        }
        _ => false,
    }
}

pub(crate) fn has_curved_geometry(model: &Model, body: BodyId) -> Result<bool> {
    for face_id in model.body_faces(body)? {
        let face = model.face(face_id)?;
        let sid = face
            .surface
            .ok_or_else(|| Error::invalid_argument("face has no surface"))?;
        if !matches!(model.geom().surface(sid)?, Surface::Plane(_)) {
            return Ok(true);
        }
    }
    for edge_id in model.body_edges(body)? {
        let edge = model.edge(edge_id)?;
        if edge.start.is_none() || edge.end.is_none() {
            return Ok(true);
        }
        let cid = edge
            .curve
            .ok_or_else(|| Error::invalid_argument("edge has no curve"))?;
        if !is_straight_edge_curve(model.geom().curve(cid)?) {
            return Ok(true);
        }
    }
    Ok(false)
}

fn check_no_widened_planar_tolerances(model: &Model, body: BodyId) -> Result<()> {
    let precision = model.precision();
    for edge in model.body_edges(body)? {
        if model
            .edge(edge)?
            .tolerance
            .is_some_and(|t| t.value() > precision.default_local())
        {
            return Err(Error::unimplemented(
                "planar operations on widened edge tolerances",
            ));
        }
    }
    for vertex in model.body_vertices(body)? {
        if model
            .vertex(vertex)?
            .tolerance
            .is_some_and(|t| t.value() > precision.default_local())
        {
            return Err(Error::unimplemented(
                "planar operations on widened vertex tolerances",
            ));
        }
    }
    Ok(())
}

/// Oriented material-boundary polygon loop on a planar face.
/// `points` runs counter-clockwise around the outward material normal for outer loops,
/// and clockwise around the outward material normal for hole/cavity loops.
struct OrientedPlanarLoop {
    plane: Plane,
    points: Vec<Point3>,
}

fn extract_planar_loops(
    model: &Model,
    body: BodyId,
) -> Result<(Vec<OrientedPlanarLoop>, Vec<Point3>)> {
    body_check_complete(model, body)?;
    if model.body(body)?.kind != BodyKind::Solid {
        return Err(Error::invalid_argument("operation requires a solid"));
    }
    check_no_widened_planar_tolerances(model, body)?;
    let p = model.precision();

    let mut all_vertices = Vec::new();
    for vid in model.body_vertices(body)? {
        all_vertices.push(model.vertex(vid)?.point);
    }
    if all_vertices.is_empty() {
        return Err(Error::degenerate("planar solid has no vertices"));
    }

    let material = |shell: Option<ShellId>| -> Result<bool> {
        match shell {
            Some(s) => Ok(model.region(model.shell(s)?.region)?.solid),
            None => Ok(false),
        }
    };

    let mut loops = Vec::new();
    for face_id in model.body_faces(body)? {
        let face = model.face(face_id)?;
        let out = material(face.back)?;
        if out == material(face.front)? {
            continue;
        }
        let sid = face
            .surface
            .ok_or_else(|| Error::invalid_argument("face has no surface"))?;
        let Surface::Plane(raw_plane) = model.geom().surface(sid)? else {
            return Err(Error::invalid_argument("expected planar face"));
        };
        let outward_positive = (face.sense == Sense::Positive) == out;
        let plane = if outward_positive {
            *raw_plane
        } else {
            opposite(*raw_plane, p)?
        };

        for &lp_id in &face.loops {
            let mut pts = Vec::new();
            for &fin_id in &model.loop_(lp_id)?.fins {
                let (start, _) = model.fin_vertices(fin_id)?;
                let v = start.ok_or_else(|| Error::invalid_argument("ring edge on planar loop"))?;
                pts.push(model.vertex(v)?.point);
            }
            if pts.len() < 3 {
                return Err(Error::degenerate(
                    "planar loop has fewer than three vertices",
                ));
            }
            if !out {
                pts.reverse();
            }
            loops.push(OrientedPlanarLoop { plane, points: pts });
        }
    }
    if loops.is_empty() {
        return Err(Error::degenerate(
            "planar solid has no material boundary loops",
        ));
    }
    Ok((loops, all_vertices))
}

fn dedup_planes(
    loops_a: &[OrientedPlanarLoop],
    loops_b: &[OrientedPlanarLoop],
    p: &Precision,
) -> Result<Vec<Plane>> {
    let mut planes: Vec<Plane> = Vec::new();
    for lp in loops_a.iter().chain(loops_b.iter()) {
        let mut covered = false;
        for &existing in &planes {
            let mut all_on_plane = true;
            for &q in &lp.points {
                if side(existing, q, p)? != Sign::Zero {
                    all_on_plane = false;
                    break;
                }
            }
            if all_on_plane {
                covered = true;
                break;
            }
        }
        if !covered {
            planes.push(lp.plane);
        }
    }
    Ok(planes)
}

fn make_bounding_box_poly(points: &[Point3], p: &Precision) -> Result<Poly> {
    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    let mut min_z = f64::INFINITY;
    let mut max_z = f64::NEG_INFINITY;
    for q in points {
        min_x = min_x.min(q.x);
        max_x = max_x.max(q.x);
        min_y = min_y.min(q.y);
        max_y = max_y.max(q.y);
        min_z = min_z.min(q.z);
        max_z = max_z.max(q.z);
    }
    let span = (max_x - min_x)
        .max(max_y - min_y)
        .max(max_z - min_z)
        .max(p.linear() * 64.0);
    let max_coord = min_x
        .abs()
        .max(max_x.abs())
        .max(min_y.abs())
        .max(max_y.abs())
        .max(min_z.abs())
        .max(max_z.abs());
    let room = (p.size() * 0.48 - max_coord).max(p.linear() * 16.0);
    let margin = (span * 0.25).min(room);

    let x0 = min_x - margin;
    let x1 = max_x + margin;
    let y0 = min_y - margin;
    let y1 = max_y + margin;
    let z0 = min_z - margin;
    let z1 = max_z + margin;

    let p000 = Point3::new(x0, y0, z0);
    let p100 = Point3::new(x1, y0, z0);
    let p110 = Point3::new(x1, y1, z0);
    let p010 = Point3::new(x0, y1, z0);
    let p001 = Point3::new(x0, y0, z1);
    let p101 = Point3::new(x1, y0, z1);
    let p111 = Point3::new(x1, y1, z1);
    let p011 = Point3::new(x0, y1, z1);

    let mk = |pts: [Point3; 4]| -> Result<Polygon> {
        let a = pts[0];
        let b = pts[1];
        let c = pts[2];
        let frame = Frame::new(a, (b - a).cross(c - a), b - a, p)?;
        Ok(Polygon {
            points: pts.to_vec(),
            plane: Plane::new(frame),
        })
    };

    Ok(Poly {
        faces: vec![
            mk([p000, p010, p110, p100])?,
            mk([p001, p101, p111, p011])?,
            mk([p000, p100, p101, p001])?,
            mk([p010, p011, p111, p110])?,
            mk([p000, p001, p011, p010])?,
            mk([p100, p110, p111, p101])?,
        ],
    })
}

fn cell_interior_point(cell: &Poly, p: &Precision) -> Result<Point3> {
    let pts = unique(
        cell.faces
            .iter()
            .flat_map(|f| f.points.iter().copied())
            .collect(),
        p,
    )?;
    if pts.len() < 4 {
        return Err(Error::degenerate(
            "arrangement cell has fewer than four vertices",
        ));
    }
    let inv = 1.0 / (pts.len() as f64);
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut sz = 0.0;
    for q in &pts {
        sx += q.x;
        sy += q.y;
        sz += q.z;
    }
    Ok(Point3::new(sx * inv, sy * inv, sz * inv))
}

/// Exact Van Oosterom-Strackee generalized solid-angle winding classification of an
/// off-boundary query point `q` against oriented B-rep boundary loops.
fn winding_inside(q: Point3, loops: &[OrientedPlanarLoop], p: &Precision) -> Result<bool> {
    let mut omega_sum = 0.0_f64;
    let mut tri_count = 0usize;
    for lp in loops {
        let a = lp.points[0] - q;
        let la = a.length();
        if (Interval::point(la) - Interval::point(p.default_local())).sign() != Some(Sign::Positive)
        {
            return Err(Error::unimplemented(
                "query point lies on planar loop vertex",
            ));
        }
        for pair in lp.points[1..].windows(2) {
            let b = pair[0] - q;
            let c = pair[1] - q;
            let lb = b.length();
            let lc = c.length();
            let num = a.dot(b.cross(c));
            let den = la * lb * lc + a.dot(b) * lc + b.dot(c) * la + c.dot(a) * lb;
            omega_sum += 2.0 * num.atan2(den);
            tri_count += 1;
        }
    }
    let w = omega_sum / (4.0 * PI);
    let err = p.angular() * ((tri_count + 1) as f64);
    let w_iv = Interval::new((w - err).next_down(), (w + err).next_up())
        .ok_or_else(|| Error::degenerate("nonfinite solid-angle winding"))?;
    if (w_iv - Interval::point(0.75)).sign() == Some(Sign::Positive)
        && (w_iv - Interval::point(1.25)).sign() == Some(Sign::Negative)
    {
        return Ok(true);
    }
    if (w_iv + Interval::point(0.25)).sign() == Some(Sign::Positive)
        && (w_iv - Interval::point(0.25)).sign() == Some(Sign::Negative)
    {
        return Ok(false);
    }
    Err(Error::unimplemented(
        "planar solid-angle winding classification unresolved",
    ))
}

fn planar_arrangement_classified(
    model: &Model,
    first: BodyId,
    second: BodyId,
) -> Result<Vec<(Poly, bool, bool)>> {
    let p = *model.precision();
    let (loops_a, mut verts) = extract_planar_loops(model, first)?;
    let (loops_b, verts_b) = extract_planar_loops(model, second)?;
    verts.extend(verts_b);
    let planes = dedup_planes(&loops_a, &loops_b, &p)?;
    let bbox = make_bounding_box_poly(&verts, &p)?;
    let all_cells = split_cells_with_budget(vec![bbox], &planes, &p, NONCONVEX_CELL_BUDGET)?;

    let mut out = Vec::new();
    for cell in all_cells {
        let q = cell_interior_point(&cell, &p)?;
        let in_a = winding_inside(q, &loops_a, &p)?;
        let in_b = winding_inside(q, &loops_b, &p)?;
        if in_a || in_b {
            out.push((cell, in_a, in_b));
        }
    }
    Ok(out)
}

fn decompose_planar_solid_cells(model: &Model, solid: BodyId) -> Result<Vec<Poly>> {
    if let Ok(poly) = read(model, solid) {
        return Ok(vec![poly]);
    }
    let p = *model.precision();
    let (loops, verts) = extract_planar_loops(model, solid)?;
    let planes = dedup_planes(&loops, &[], &p)?;
    let bbox = make_bounding_box_poly(&verts, &p)?;
    let all_cells = split_cells_with_budget(vec![bbox], &planes, &p, NONCONVEX_CELL_BUDGET)?;
    let mut kept = Vec::new();
    for cell in all_cells {
        let q = cell_interior_point(&cell, &p)?;
        if winding_inside(q, &loops, &p)? {
            kept.push(cell);
        }
    }
    Ok(kept)
}

/// Assemble a cellular `BodyKind::General` body from convex cells tagged with positive
/// region provenance IDs (`cell_tags[i] > 0`). Cells with equal tags that share a 2D
/// facet are merged into the same solid `Region`; facets shared between distinct solid
/// `Region`s are retained once as internal two-sided partition `Face`s.
fn assemble_cellular_general(m: &mut Model, cells: &[Poly], cell_tags: &[usize]) -> Result<BodyId> {
    if cells.is_empty() || cells.len() != cell_tags.len() {
        return Err(Error::invalid_argument(
            "empty or mismatched cellular arrangement",
        ));
    }
    let p = *m.precision();
    let mut points = Vec::new();
    let mut uses = Vec::new();
    for (cell, poly) in cells.iter().enumerate() {
        for face in &poly.faces {
            let mut vertices = Vec::new();
            for &q in &face.points {
                let mut found = None;
                for (i, &r) in points.iter().enumerate() {
                    if boundary::near(q, r, &p)? {
                        if found.is_some() {
                            return Err(Error::unimplemented("ambiguous cellular vertex"));
                        }
                        found = Some(i);
                    }
                }
                vertices.push(match found {
                    Some(i) => i,
                    None => {
                        points.push(q);
                        points.len() - 1
                    }
                });
            }
            uses.push(Use {
                cell,
                plane: face.plane,
                vertices,
            });
        }
    }
    if points.len() > NONCONVEX_VERTEX_BUDGET {
        return Err(Error::unimplemented(
            "cellular arrangement vertex budget exceeded",
        ));
    }

    let mut facets: BTreeMap<Vec<usize>, Vec<usize>> = BTreeMap::new();
    for (i, f) in uses.iter_mut().enumerate() {
        f.vertices = conform(&points, &f.vertices, &p)?;
        let mut key = f.vertices.clone();
        key.sort_unstable();
        facets.entry(key).or_default().push(i);
    }

    let mut same_tag_adj = vec![Vec::new(); cells.len()];
    for indices in facets.values() {
        if let [ua, ub] = indices.as_slice() {
            let a = &uses[*ua];
            let b = &uses[*ub];
            if a.cell == b.cell || !same_cycle(&a.vertices, &b.vertices) {
                return Err(Error::unimplemented(
                    "cellular interface orientation mismatch",
                ));
            }
            if cell_tags[a.cell] == cell_tags[b.cell] {
                same_tag_adj[a.cell].push(b.cell);
                same_tag_adj[b.cell].push(a.cell);
            }
        } else if indices.len() > 2 {
            return Err(Error::unimplemented("nonmanifold facet incidence"));
        }
    }

    let cell_groups = components(&same_tag_adj);
    let mut region_of_cell = vec![0usize; cells.len()];
    for (reg_idx, grp) in cell_groups.iter().enumerate() {
        for &c in grp {
            region_of_cell[c] = reg_idx;
        }
    }

    // Collect void-facing facets `[ua]` and shared internal partition facets `[ua, ub]`.
    let mut void_uses: Vec<usize> = Vec::new();
    let mut internal_pairs: Vec<(usize, usize)> = Vec::new();
    for indices in facets.values() {
        match indices.as_slice() {
            [ua] => void_uses.push(*ua),
            [ua, ub] => {
                let ra = region_of_cell[uses[*ua].cell];
                let rb = region_of_cell[uses[*ub].cell];
                if ra != rb {
                    if ra < rb {
                        internal_pairs.push((*ua, *ub));
                    } else {
                        internal_pairs.push((*ub, *ua));
                    }
                }
            }
            _ => return Err(Error::unimplemented("unexpected facet multiplicity")),
        }
    }

    // Group void-facing facets into connected 2-manifold void shells so enclosed
    // finite void cavities get their own `solid: false` regions.
    let mut void_edge_uses: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (vi, &u_idx) in void_uses.iter().enumerate() {
        let verts = &uses[u_idx].vertices;
        for (k, &a) in verts.iter().enumerate() {
            let b = verts[(k + 1) % verts.len()];
            void_edge_uses
                .entry((a.min(b), a.max(b)))
                .or_default()
                .push(vi);
        }
    }
    let mut void_neighbors = vec![Vec::new(); void_uses.len()];
    for inc in void_edge_uses.values() {
        if let [a, b] = inc.as_slice()
            && a != b
        {
            void_neighbors[*a].push(*b);
            void_neighbors[*b].push(*a);
        }
    }
    let mut void_use_is_cavity = vec![None::<usize>; void_uses.len()];
    let mut num_cavities = 0usize;
    for grp in components(&void_neighbors) {
        let shell_refs: Vec<&Use> = grp.iter().map(|&vi| &uses[void_uses[vi]]).collect();
        if volume_sign(&shell_refs, &points)? == Sign::Negative {
            let cav_idx = num_cavities;
            num_cavities += 1;
            for &vi in &grp {
                void_use_is_cavity[vi] = Some(cav_idx);
            }
        }
    }

    let mut raw = m.raw();
    let body = raw.insert_body(Body {
        kind: BodyKind::General,
        regions: Vec::new(),
    })?;

    // Region 0: infinite void.
    let inf_void_region = raw.insert_region(Region {
        body,
        solid: false,
        shells: Vec::new(),
    })?;
    let inf_void_shell = raw.insert_shell(Shell {
        region: inf_void_region,
        faces: Vec::new(),
        wire_edges: Vec::new(),
        acorn_vertices: Vec::new(),
    })?;
    raw.region_mut(inf_void_region)?.shells.push(inf_void_shell);
    raw.body_mut(body)?.regions.push(inf_void_region);

    // Solid regions `0..cell_groups.len()`.
    let mut solid_shells = Vec::with_capacity(cell_groups.len());
    for _ in 0..cell_groups.len() {
        let reg = raw.insert_region(Region {
            body,
            solid: true,
            shells: Vec::new(),
        })?;
        let sh = raw.insert_shell(Shell {
            region: reg,
            faces: Vec::new(),
            wire_edges: Vec::new(),
            acorn_vertices: Vec::new(),
        })?;
        raw.region_mut(reg)?.shells.push(sh);
        raw.body_mut(body)?.regions.push(reg);
        solid_shells.push(sh);
    }

    // Finite internal void cavity regions (if any).
    let mut cavity_void_shells = Vec::with_capacity(num_cavities);
    for _ in 0..num_cavities {
        let reg = raw.insert_region(Region {
            body,
            solid: false,
            shells: Vec::new(),
        })?;
        let sh = raw.insert_shell(Shell {
            region: reg,
            faces: Vec::new(),
            wire_edges: Vec::new(),
            acorn_vertices: Vec::new(),
        })?;
        raw.region_mut(reg)?.shells.push(sh);
        raw.body_mut(body)?.regions.push(reg);
        cavity_void_shells.push(sh);
    }

    let vertex_ids = points
        .iter()
        .map(|&point| {
            raw.insert_vertex(Vertex {
                point,
                tolerance: None,
            })
        })
        .collect::<Result<Vec<_>>>()?;

    // Canonical undirected straight edges keyed by `(min_v, max_v)`.
    let mut edge_map: BTreeMap<(usize, usize), (EdgeId, f64)> = BTreeMap::new();

    let mut build_planar_face =
        |u_ref: &Use, front_shell: ShellId, back_shell: ShellId| -> Result<FaceId> {
            let surf_id = raw.geom_mut().add_surface(Surface::Plane(u_ref.plane))?;
            let face_id = raw.insert_face(Face {
                front: Some(front_shell),
                back: Some(back_shell),
                loops: Vec::new(),
                surface: Some(surf_id),
                sense: Sense::Positive,
            })?;
            let lp_id = raw.insert_loop(Loop {
                face: face_id,
                fins: Vec::new(),
            })?;
            let frame = u_ref.plane.frame();
            for (k, &va) in u_ref.vertices.iter().enumerate() {
                let vb = u_ref.vertices[(k + 1) % u_ref.vertices.len()];
                let key = (va.min(vb), va.max(vb));
                let forward = va < vb;
                let (edge_id, len) = if let Some(&entry) = edge_map.get(&key) {
                    entry
                } else {
                    let p0 = points[key.0];
                    let p1 = points[key.1];
                    let line = Line::through(p0, p1, &p)?;
                    let hi = line.closest_param(p1);
                    let cid = raw.geom_mut().add_curve(Curve::Line(line))?;
                    let eid = raw.insert_edge(Edge {
                        fins: Vec::new(),
                        start: Some(vertex_ids[key.0]),
                        end: Some(vertex_ids[key.1]),
                        curve: Some(cid),
                        tolerance: None,
                    })?;
                    edge_map.insert(key, (eid, hi));
                    (eid, hi)
                };
                let sense = if forward {
                    Sense::Positive
                } else {
                    Sense::Negative
                };
                let fin_id = raw.insert_fin(Fin {
                    owner: lp_id,
                    edge: edge_id,
                    sense,
                })?;
                raw.edge_mut(edge_id)?.fins.push(fin_id);
                raw.loop_mut(lp_id)?.fins.push(fin_id);

                // `FinGeometry.pcurve` is always parameterized in the edge's positive direction
                // (`key.0 -> key.1`), matching `edge_range = [0, len]`.
                let uv0 = frame.to_local(points[key.0]);
                let uv1 = frame.to_local(points[key.1]);
                let pcurve = boundary::line(
                    Point3::new(uv0.x, uv0.y, 0.0),
                    Point3::new(uv1.x, uv1.y, 0.0),
                )?;
                raw.set_fin_geometry(
                    fin_id,
                    FinGeometry {
                        pcurve,
                        edge_range: gensolid_geom::ParamRange::bounded(0.0, len),
                    },
                )?;
            }
            raw.face_mut(face_id)?.loops.push(lp_id);
            raw.shell_mut(front_shell)?.faces.push(face_id);
            if back_shell != front_shell {
                raw.shell_mut(back_shell)?.faces.push(face_id);
            }
            Ok(face_id)
        };

    for (vi, &u_idx) in void_uses.iter().enumerate() {
        let u_ref = &uses[u_idx];
        let solid_sh = solid_shells[region_of_cell[u_ref.cell]];
        let void_sh = match void_use_is_cavity[vi] {
            Some(cav_idx) => cavity_void_shells[cav_idx],
            None => inf_void_shell,
        };
        build_planar_face(u_ref, void_sh, solid_sh)?;
    }

    for &(ua, ub) in &internal_pairs {
        let u_ref = &uses[ua];
        let back_sh = solid_shells[region_of_cell[u_ref.cell]];
        let front_sh = solid_shells[region_of_cell[uses[ub].cell]];
        build_planar_face(u_ref, front_sh, back_sh)?;
    }

    body_check_complete(m, body)?;
    Ok(body)
}

fn point_in_2d_loops(pt: Point2, loops: &[Vec<Point2>], p: &Precision) -> Result<bool> {
    let tol_sq = Interval::point(p.default_local()).sqr();
    for lp in loops {
        for (i, &a) in lp.iter().enumerate() {
            let b = lp[(i + 1) % lp.len()];
            let dx = Interval::point(b.x) - Interval::point(a.x);
            let dy = Interval::point(b.y) - Interval::point(a.y);
            let qx = Interval::point(pt.x) - Interval::point(a.x);
            let qy = Interval::point(pt.y) - Interval::point(a.y);
            let d_ab = qx.sqr() + qy.sqr();
            if (d_ab - tol_sq).sign() != Some(Sign::Positive) {
                return Ok(true);
            }
            let l2 = dx.sqr() + dy.sqr();
            let proj = qx * dx + qy * dy;
            if proj.sign() != Some(Sign::Negative) && (l2 - proj).sign() != Some(Sign::Negative) {
                let cross = qx * dy - qy * dx;
                if (cross.sqr() - tol_sq * l2).sign() != Some(Sign::Positive) {
                    return Ok(true);
                }
            }
        }
    }

    let mut winding = 0i32;
    for lp in loops {
        for (i, &a) in lp.iter().enumerate() {
            let b = lp[(i + 1) % lp.len()];
            let ay_le =
                (Interval::point(a.y) - Interval::point(pt.y)).sign() != Some(Sign::Positive);
            let by_gt =
                (Interval::point(b.y) - Interval::point(pt.y)).sign() == Some(Sign::Positive);
            if ay_le && by_gt {
                if orient2d(a, b, pt) == Some(Sign::Positive) {
                    winding += 1;
                }
            } else if !ay_le && !by_gt && orient2d(a, b, pt) == Some(Sign::Negative) {
                winding -= 1;
            }
        }
    }
    Ok(winding != 0)
}

fn extract_planar_sheet(model: &Model, sheet: BodyId) -> Result<(Plane, Vec<Vec<Point2>>)> {
    body_check_complete(model, sheet)?;
    if model.body(sheet)?.kind != BodyKind::Sheet {
        return Err(Error::invalid_argument(
            "splitting tool must be a sheet body",
        ));
    }
    check_no_widened_planar_tolerances(model, sheet)?;
    let p = model.precision();
    let face_ids = model.body_faces(sheet)?;
    if face_ids.is_empty() {
        return Err(Error::invalid_argument("splitting sheet has no faces"));
    }

    let mut ref_plane: Option<Plane> = None;
    let mut loops_2d = Vec::new();
    for face_id in face_ids {
        let face = model.face(face_id)?;
        let sid = face
            .surface
            .ok_or_else(|| Error::invalid_argument("sheet face has no surface"))?;
        let Surface::Plane(raw_plane) = model.geom().surface(sid)? else {
            return Err(Error::unimplemented(
                "body_split_solid_by_sheet currently requires a planar sheet",
            ));
        };
        let face_plane = if face.sense == Sense::Positive {
            *raw_plane
        } else {
            opposite(*raw_plane, p)?
        };
        let plane = match ref_plane {
            Some(existing) => existing,
            None => {
                ref_plane = Some(face_plane);
                face_plane
            }
        };
        for &lp_id in &face.loops {
            let mut pts2 = Vec::new();
            for &fin_id in &model.loop_(lp_id)?.fins {
                let (start, _) = model.fin_vertices(fin_id)?;
                let v = start.ok_or_else(|| {
                    Error::unimplemented("sheet boundary requires bounded straight edges")
                })?;
                let q = model.vertex(v)?.point;
                if side(plane, q, p)? != Sign::Zero {
                    return Err(Error::invalid_argument(
                        "sheet faces are not coplanar within local tolerance",
                    ));
                }
                let loc = plane.frame().to_local(q);
                pts2.push(Point2::new(loc.x, loc.y));
            }
            if pts2.len() < 3 {
                return Err(Error::degenerate(
                    "sheet loop has fewer than three vertices",
                ));
            }
            // Ensure consistent orientation in `plane`'s local XY frame.
            if face.sense != Sense::Positive && plane.frame().z().dot(raw_plane.frame().z()) > 0.0 {
                pts2.reverse();
            }
            loops_2d.push(pts2);
        }
    }
    let plane = ref_plane.ok_or_else(|| Error::invalid_argument("empty sheet"))?;
    Ok((plane, loops_2d))
}

/// Regularized Boolean on planar (convex or non-convex, holed, cavitated, chained) or
/// curved B-rep solids. Returns one checked `BodyKind::Solid` per connected material
/// component, including finite cavity regions when present.
pub fn body_boolean(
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
    if has_curved_geometry(model, first)? || has_curved_geometry(model, second)? {
        return crate::boolean_curved::body_boolean_curved(model, first, second, operation);
    }

    if let (Ok(a), Ok(b)) = (read(model, first), read(model, second)) {
        let p = *model.precision();
        let planes: Vec<_> = a.faces.iter().chain(&b.faces).map(|f| f.plane).collect();
        let cells = match operation {
            BooleanOperation::Difference => difference(&a, &b, &p)?,
            BooleanOperation::Union => {
                let mut cells = difference(&a, &b, &p)?;
                cells.push(b);
                cells
            }
            BooleanOperation::Intersection => {
                let mut cell = Some(a);
                for face in b.faces {
                    if let Some(c) = cell {
                        cell = clip(&c, face.plane, &p)?;
                    } else {
                        break;
                    }
                }
                cell.into_iter().collect()
            }
        };
        let arrangement = split_cells(cells, &planes, &p)?;
        return model.transaction(|m| fuse(m, &arrangement));
    }

    let classified = planar_arrangement_classified(model, first, second)?;
    let mut kept = Vec::new();
    for (cell, in_a, in_b) in classified {
        let take = match operation {
            BooleanOperation::Intersection => in_a && in_b,
            BooleanOperation::Difference => in_a && !in_b,
            BooleanOperation::Union => in_a || in_b,
        };
        if take {
            kept.push(cell);
        }
    }
    model.transaction(|m| fuse_with_budget(m, &kept, NONCONVEX_VERTEX_BUDGET))
}

/// Non-manifold cellular Boolean partitioning two planar solids into a single checked
/// `BodyKind::General` body containing disjoint solid `Region`s for `A \ B`, `A ∩ B`,
/// and `B \ A`, sharing two-sided internal partition `Face`s and non-manifold boundary edges.
pub fn body_boolean_nonmanifold(
    model: &mut Model,
    first: BodyId,
    second: BodyId,
) -> Result<BodyId> {
    let classified = planar_arrangement_classified(model, first, second)?;
    if classified.is_empty() {
        return Err(Error::degenerate("cellular Boolean has no solid regions"));
    }
    let mut cells = Vec::with_capacity(classified.len());
    let mut tags = Vec::with_capacity(classified.len());
    for (cell, in_a, in_b) in classified {
        let tag = match (in_a, in_b) {
            (true, false) => 1usize,
            (true, true) => 2usize,
            (false, true) => 3usize,
            (false, false) => continue,
        };
        cells.push(cell);
        tags.push(tag);
    }
    model.transaction(|m| assemble_cellular_general(m, &cells, &tags))
}

/// Split a planar solid by a coplanar `BodyKind::Sheet` that completely severs at least
/// one cross-section of the solid, returning a checked multi-region `BodyKind::General`
/// body whose solid `Region`s share internal partition `Face`(s) on the sheet plane.
pub fn body_split_solid_by_sheet(
    model: &mut Model,
    solid: BodyId,
    sheet: BodyId,
) -> Result<BodyId> {
    let p = *model.precision();
    let (sheet_plane, sheet_loops) = extract_planar_sheet(model, sheet)?;
    let rev_plane = opposite(sheet_plane, &p)?;
    let base_cells = decompose_planar_solid_cells(model, solid)?;

    let mut cells = Vec::new();
    let mut tags = Vec::new();
    let mut has_neg = false;
    let mut has_pos = false;

    for cell in base_cells {
        let neg_part = clip(&cell, sheet_plane, &p)?;
        let pos_part = clip(&cell, rev_plane, &p)?;
        if neg_part.is_some() && pos_part.is_some() {
            // Verify every vertex (and centroid) of the cut cap on `sheet_plane` is covered by `sheet`.
            if let Some(ref np) = neg_part {
                for f in &np.faces {
                    let mut on_cut = true;
                    for &q in &f.points {
                        if side(sheet_plane, q, &p)? != Sign::Zero {
                            on_cut = false;
                            break;
                        }
                    }
                    if on_cut {
                        let mut cx = 0.0;
                        let mut cy = 0.0;
                        for &q in &f.points {
                            let loc = sheet_plane.frame().to_local(q);
                            cx += loc.x;
                            cy += loc.y;
                            if !point_in_2d_loops(Point2::new(loc.x, loc.y), &sheet_loops, &p)? {
                                return Err(Error::invalid_argument(
                                    "splitting sheet does not cover the full solid cross-section",
                                ));
                            }
                        }
                        let inv = 1.0 / (f.points.len() as f64);
                        if !point_in_2d_loops(Point2::new(cx * inv, cy * inv), &sheet_loops, &p)? {
                            return Err(Error::invalid_argument(
                                "splitting sheet hole uncovers solid cross-section",
                            ));
                        }
                    }
                }
            }
        }
        if let Some(np) = neg_part {
            has_neg = true;
            cells.push(np);
            tags.push(1usize);
        }
        if let Some(pp) = pos_part {
            has_pos = true;
            cells.push(pp);
            tags.push(2usize);
        }
    }

    if !has_neg || !has_pos {
        return Err(Error::invalid_argument(
            "splitting sheet plane does not intersect the solid interior",
        ));
    }

    model.transaction(|m| assemble_cellular_general(m, &cells, &tags))
}
