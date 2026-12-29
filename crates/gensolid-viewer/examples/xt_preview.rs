//! Read one XT file from stdin and write a compact display scene to stdout.
//! Pass --wire to sample XT curves directly or --strict to require a
//! checked import. --faces triangulates the original trim loops directly.
//! All coordinates retain the source units.

use std::collections::{HashMap, HashSet};
use std::f64::consts::TAU;
use std::io::{self, Read, Write};
use std::process::ExitCode;

use gensolid_core::{Error, Precision, Result, Tolerance, effective_tolerance};
use gensolid_geom::{Curve, Surface};
use gensolid_math::{Aabb, Interval, Point3, Sign, Vec3};
use gensolid_mesh::body_tessellate_with_edges;
use gensolid_topo::{BodyId, BodyKind, EdgeId, Model};
use serde::Serialize;

#[derive(Serialize)]
struct Preview {
    #[serde(skip)]
    worst_interior_dot: f64,
    kind: &'static str,
    positions: Vec<f64>,
    triangles: Vec<usize>,
    lines: Vec<usize>,
    bodies: usize,
    checked: bool,
    meshed_bodies: usize,
    missing_edges: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    face_mesh: Option<FaceInfo>,
    schema: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    diagnostic: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    warning: Option<String>,
}

#[derive(Serialize)]
struct FaceInfo {
    source_faces: usize,
    meshed_faces: usize,
    interpolated_faces: usize,
    unpaired_edges: usize,
}

fn xyz(point: Point3) -> [f64; 3] {
    [point.x, point.y, point.z]
}

/// XT imports orient edges in increasing carrier direction. Sample only the trimmed
/// interval, including periodic arcs that straddle the carrier's parameter seam.
fn edge_points(model: &Model, id: EdgeId) -> Result<Vec<Point3>> {
    let edge = model.edge(id)?;
    let cid = edge
        .curve
        .ok_or_else(|| Error::unsupported("missing edge curve"))?;
    let geom = model.geom();
    let curve = geom.curve(cid)?;
    let range = curve.range();
    let (lo, hi, start, end) = match (edge.start, edge.end) {
        (Some(a), Some(b)) => {
            let a = model.vertex(a)?;
            let b = model.vertex(b)?;
            if matches!(curve, Curve::Line(_)) {
                return Ok(vec![a.point, b.point]);
            }
            let precision = model.precision();
            let project = |point: Point3, bound: f64, local| -> Result<f64> {
                // A closed spline can project its coincident ends to the same knot.
                let tol = effective_tolerance(edge.tolerance, precision)
                    + effective_tolerance(local, precision);
                if curve.parameter_knots().is_some()
                    && geom.eval_curve(cid, bound)?.point.distance(point) <= tol
                {
                    return Ok(bound);
                }
                Ok(geom.project_to_curve(cid, point, precision)?.param)
            };
            let lo = project(a.point, range.lo, a.tolerance)?;
            let mut hi = project(b.point, range.hi, b.tolerance)?;
            if let Some(period) = range.period()
                && hi <= lo
            {
                hi += period;
            }
            (lo, hi, a.point, b.point)
        }
        (None, None) if range.is_bounded() => (
            range.lo,
            range.hi,
            geom.eval_curve(cid, range.lo)?.point,
            geom.eval_curve(cid, range.hi)?.point,
        ),
        _ => return Err(Error::unsupported("unbounded XT edge")),
    };
    if hi <= lo {
        return Err(Error::degenerate("invalid XT edge interval"));
    }

    let mut points = vec![start];
    match curve {
        Curve::Circle(_)
        | Curve::Ellipse(_)
        | Curve::CylinderSection(_)
        | Curve::QuadricSection(_)
        | Curve::BlendContact(_)
        | Curve::TorusSection(_) => {
            let segments = (((hi - lo) / TAU * 96.0).ceil() as usize).max(2);
            for i in 1..segments {
                let t = lo + (hi - lo) * i as f64 / segments as f64;
                points.push(geom.eval_curve(cid, t)?.point);
            }
        }
        _ if curve.parameter_knots().is_some() => {
            // Sampling each span preserves short features even on nonuniform splines.
            // A seam-crossing edge also uses the first spans of the next
            // period. Exclude exterior knots of unclamped periodic splines.
            for shift in std::iter::once(0.).chain(range.period().filter(|_| hi > range.hi)) {
                for span in curve.parameter_knots().unwrap_or_default().windows(2) {
                    let a = (span[0].max(range.lo) + shift).max(lo);
                    let b = (span[1].min(range.hi) + shift).min(hi);
                    if b > a {
                        if a > lo {
                            points.push(geom.eval_curve(cid, a)?.point);
                        }
                        for i in 1..12 {
                            points.push(geom.eval_curve(cid, a + (b - a) * i as f64 / 12.0)?.point);
                        }
                    }
                }
            }
        }
        _ => return Err(Error::unsupported("unsupported XT edge curve")),
    }
    points.push(end);
    Ok(points)
}

/// Choose a display resolution per body, including closed surfaces with no edges.
fn display_chord(model: &Model, body: BodyId, wire: &[Point3]) -> Result<Tolerance> {
    let p = model.precision();
    let mut size =
        Aabb::from_points(wire.iter().copied()).map_or(0.0, |bounds| bounds.diagonal().length());
    for face in model.body_faces(body)? {
        let face = model.face(face)?;
        if face.loops.is_empty()
            && let Some(id) = face.surface
        {
            let diameter = match model.geom().surface(id)? {
                Surface::Sphere(s) => s.radius() * 2.0,
                Surface::Torus(t) => (t.radii().0 + t.radii().1) * 2.0,
                Surface::BSurface(s) => Aabb::from_points(s.points().iter().copied())
                    .map_or(0.0, |b| b.diagonal().length()),
                _ => 0.0,
            };
            size = size.max(diameter);
        }
    }
    Tolerance::new((size / 512.0).max(p.linear() * 64.0), p)
}

/// A closed solid must have exactly one reverse half-edge for each
/// directed triangle edge. A checked B-rep alone does not imply this.
fn paired(triangles: &[[usize; 3]]) -> bool {
    let mut seen = HashSet::new();
    for &[a, b, c] in triangles {
        for (i, j) in [(a, b), (b, c), (c, a)] {
            if i == j || !seen.insert((i, j)) {
                return false;
            }
        }
    }
    !seen.is_empty() && seen.iter().all(|&(i, j)| seen.contains(&(j, i)))
}

/// Rank alternative display meshes by their worst change of normal inside
/// a face. Sharp edges explicitly present in the XT are excluded. A collapsed
/// triangle has no display normal, even if all directed edges are paired.
fn interior_quality(
    points: &[Point3],
    triangles: &[[usize; 3]],
    lines: &[[usize; 2]],
) -> Result<f64> {
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let boundary: HashSet<_> = lines.iter().map(|&[a, b]| key(a, b)).collect();
    let mut pending = HashMap::<_, Vec3>::new();
    let mut worst = 1.0f64;
    for &[i, j, k] in triangles {
        let [a, b, c] = [i, j, k].map(|id| points[id]);
        let area = (b - a).cross(c - a);
        let length = area.length();
        // Display triangles can be much smaller than the modelling
        // resolution. Only reject an undefined rendered normal here.
        if !length.is_finite() || Interval::point(length).sign() != Some(Sign::Positive) {
            return Err(Error::degenerate("collapsed XT preview triangle"));
        }
        let normal = area / length;
        for edge in [key(i, j), key(j, k), key(k, i)] {
            if !boundary.contains(&edge) {
                if let Some(other) = pending.remove(&edge) {
                    worst = worst.min(normal.dot(other));
                } else {
                    pending.insert(edge, normal);
                }
            }
        }
    }
    Ok(worst)
}

fn checked_preview(input: &[u8]) -> Result<Preview> {
    let mut warnings = Vec::new();
    let imported = gensolid_xt::read_bytes(input, Precision::DEFAULT)?;
    let model = &imported.model;
    let mut scene = Preview {
        worst_interior_dot: 1.,
        kind: "xt-wire",
        positions: Vec::new(),
        triangles: Vec::new(),
        lines: Vec::new(),
        bodies: imported.bodies.len(),
        checked: true,
        meshed_bodies: 0,
        missing_edges: 0,
        face_mesh: None,
        schema: imported.schema,
        diagnostic: None,
        warning: None,
    };
    for (index, body) in imported.bodies.into_iter().enumerate() {
        // Independent samples give a size estimate and a wire fallback.
        // For a meshed body use only the tessellator's shared boundary indices.
        let mut wire = Vec::new();
        let mut fallback_lines = Vec::new();
        let mut missed = 0;
        for edge in model.body_edges(body)? {
            match edge_points(model, edge) {
                Ok(points) => {
                    let base = scene.positions.len() / 3 + wire.len();
                    for i in 1..points.len() {
                        fallback_lines.extend([base + i - 1, base + i]);
                    }
                    wire.extend(points);
                }
                Err(_) => missed += 1,
            }
        }
        let solid = model.body(body)?.kind == BodyKind::Solid;
        let mesh = display_chord(model, body, &wire)
            .and_then(|chord| body_tessellate_with_edges(model, body, chord))
            .and_then(|(mesh, lines)| {
                if mesh.triangles.is_empty() || (solid && !paired(&mesh.triangles)) {
                    return Err(Error::degenerate(
                        "empty mesh or unpaired solid triangle edges",
                    ));
                }
                let quality = interior_quality(&mesh.vertices, &mesh.triangles, &lines)?;
                Ok((mesh, lines, quality))
            });
        match mesh {
            Ok((mesh, lines, quality)) => {
                scene.worst_interior_dot = scene.worst_interior_dot.min(quality);
                let base = scene.positions.len() / 3;
                scene
                    .lines
                    .extend(lines.into_iter().flatten().map(|i| base + i));
                scene
                    .positions
                    .extend(mesh.vertices.into_iter().flat_map(xyz));
                scene
                    .triangles
                    .extend(mesh.triangles.into_iter().flatten().map(|i| base + i));
                scene.meshed_bodies += 1;
                continue;
            }
            Err(err) => {
                scene
                    .diagnostic
                    .get_or_insert_with(|| format!("body {index}: {err}"));
            }
        }
        if wire.is_empty() {
            warnings.push(format!("body {index}: no drawable edges"));
        }
        scene.missing_edges += missed;
        scene.lines.extend(fallback_lines);
        scene.positions.extend(wire.into_iter().flat_map(xyz));
    }
    if scene.meshed_bodies == scene.bodies {
        scene.kind = "xt-mesh";
    } else if scene.meshed_bodies > 0 {
        scene.kind = "xt-partial";
        warnings.push(format!(
            "{} of {} bodies have meshes",
            scene.meshed_bodies, scene.bodies
        ));
    }
    if !warnings.is_empty() {
        scene.warning = Some(warnings.join(", "));
    }
    if scene.lines.is_empty() && scene.triangles.is_empty() {
        return Err(Error::unsupported(
            scene.warning.unwrap_or_else(|| "no XT geometry".into()),
        ));
    }
    if !scene.positions.iter().all(|x| x.is_finite()) {
        return Err(Error::degenerate("non-finite XT display coordinates"));
    }
    Ok(scene)
}

fn raw_wire(input: &[u8], diagnostic: Option<String>) -> Result<Preview> {
    let wire = gensolid_xt::read_wire_preview(input)?;
    Ok(Preview {
        kind: "xt-wire",
        worst_interior_dot: 1.,
        checked: false,
        meshed_bodies: 0,
        missing_edges: wire.missing,
        face_mesh: None,
        bodies: wire.bodies,
        positions: wire.positions,
        triangles: Vec::new(),
        lines: wire.lines,
        schema: wire.schema,
        diagnostic,
        warning: (wire.missing != 0).then(|| format!("{} 条边未能显示", wire.missing)),
    })
}

fn preview(input: &[u8]) -> Result<Preview> {
    match checked_preview(input) {
        Ok(mut scene) if scene.missing_edges > 0 => {
            // Replace only the display lines. The mesh and check status still
            // come exclusively from the validated import.
            if let Ok(wire) = gensolid_xt::read_wire_preview(input)
                && wire.bodies == scene.bodies
                && wire.missing < scene.missing_edges
            {
                let base = scene.positions.len() / 3;
                scene.lines = wire.lines.into_iter().map(|i| base + i).collect();
                scene.positions.extend(wire.positions);
                scene.missing_edges = wire.missing;
            }
            Ok(scene)
        }
        Ok(scene) => Ok(scene),
        Err(err) => raw_wire(input, Some(err.to_string()))
            .map_err(|wire| Error::new(wire.code(), format!("XT import: {err}. XT edges: {wire}"))),
    }
}

fn faces(input: &[u8], checked: bool, diagnostic: Option<String>) -> Result<Preview> {
    let mesh = gensolid_viewer::xt_mesh::read_display_mesh(input)?;
    if !mesh.missing.is_empty()
        || mesh.unpaired != 0
        || mesh.triangles.is_empty()
        || mesh.bodies == 0
    {
        return Err(Error::unsupported(format!(
            "XT mesh incomplete: {} missing faces of {}, {} unpaired edges",
            mesh.missing.len(),
            mesh.faces,
            mesh.unpaired
        )));
    }
    let worst_interior_dot = if checked {
        interior_quality(&mesh.points, &mesh.triangles, mesh.lines.as_chunks::<2>().0)?
    } else {
        1.
    };
    Ok(Preview {
        kind: "xt-display",
        worst_interior_dot,
        checked,
        positions: mesh.points.into_iter().flat_map(xyz).collect(),
        triangles: mesh.triangles.into_iter().flatten().collect(),
        lines: mesh.lines,
        bodies: mesh.bodies,
        meshed_bodies: mesh.bodies,
        missing_edges: 0,
        face_mesh: Some(FaceInfo {
            source_faces: mesh.faces,
            meshed_faces: mesh.faces - mesh.missing.len(),
            interpolated_faces: mesh.interpolated,
            unpaired_edges: mesh.unpaired,
        }),
        schema: mesh.schema,
        diagnostic,
        warning: None,
    })
}

/// Keep the import result separate from the independent display tessellator.
fn display(input: &[u8]) -> Result<Preview> {
    match preview(input) {
        Ok(scene) if scene.kind == "xt-mesh" => {
            // Opposed normals inside one face warrant trying its original
            // trim tessellation. A failed retry must not lose a complete mesh.
            if Interval::point(scene.worst_interior_dot).sign() == Some(Sign::Negative)
                && let Ok(other) = faces(input, scene.checked, scene.diagnostic.clone())
                && other.bodies == scene.bodies
                && other
                    .worst_interior_dot
                    .total_cmp(&scene.worst_interior_dot)
                    .is_gt()
            {
                return Ok(other);
            }
            Ok(scene)
        }
        Ok(mut scene) => match faces(input, scene.checked, scene.diagnostic.clone()) {
            Ok(mesh) => Ok(mesh),
            Err(error) => {
                scene.diagnostic = Some(format!(
                    "{} · {error}",
                    scene.diagnostic.as_deref().unwrap_or("XT")
                ));
                Ok(scene)
            }
        },
        Err(err) => faces(input, false, Some(err.to_string())),
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args_os().skip(1);
    let mut bytes = Vec::new();
    io::stdin().lock().read_to_end(&mut bytes)?;
    let scene = match (args.next(), args.next()) {
        (None, None) => display(&bytes)?,
        (Some(arg), None) if arg == "--faces" => faces(&bytes, false, None)?,
        (Some(arg), None) if arg == "--faces-or-wire" => {
            faces(&bytes, false, None).or_else(|e| raw_wire(&bytes, Some(e.to_string())))?
        }
        (Some(arg), None) if arg == "--wire" => raw_wire(&bytes, None)?,
        (Some(arg), None) if arg == "--strict" => checked_preview(&bytes)?,
        _ => {
            return Err(
                "usage: xt_preview [--wire | --strict | --faces | --faces-or-wire] < input.x_t"
                    .into(),
            );
        }
    };
    let mut output = io::BufWriter::new(io::stdout().lock());
    serde_json::to_writer(&mut output, &scene)?;
    output.flush()?;
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{}", error.to_string().replace(['\r', '\n'], " "));
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn display_quality_detects_collapsed_triangles_and_respects_trim_edges() -> Result<()> {
        let p = Precision::DEFAULT;
        let points = [
            Point3::ORIGIN,
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(1., 1., 0.),
        ];
        let overlap = [[0, 1, 2], [1, 0, 3]];
        assert!(interior_quality(&points, &overlap, &[])?.is_sign_negative());
        assert!(interior_quality(&points, &overlap, &[[1, 0]])?.is_sign_positive());
        assert!(interior_quality(&points, &[[0, 0, 2]], &[]).is_err());
        let tiny = points.map(|q| Point3::ORIGIN + q.to_vec() * (p.solver() / 2.));
        assert!(interior_quality(&tiny, &[[0, 1, 2]], &[])?.is_sign_positive());
        Ok(())
    }

    #[test]
    fn triangle_pairing_rejects_holes_and_overlapping_faces() {
        let tetrahedron = [[0, 1, 2], [1, 0, 3], [2, 1, 3], [0, 2, 3]];
        assert!(paired(&tetrahedron));
        assert!(!paired(&tetrahedron[..3]));
        assert!(!paired(&tetrahedron.repeat(2)));
    }

    #[test]
    fn original_xt_closed_surface_has_both_display_modes() -> Result<()> {
        let xt = include_bytes!("../../../corpus/automate-smoke/351224.x_t");
        let solid = checked_preview(xt)?;
        assert!(solid.checked);
        assert_eq!(solid.kind, "xt-mesh");
        assert_eq!(solid.meshed_bodies, 1);
        assert!(!solid.triangles.is_empty());
        let wire = raw_wire(xt, None)?;
        assert_eq!(wire.missing_edges, 0);
        assert!(!wire.lines.is_empty());
        assert!(!wire.checked);
        Ok(())
    }

    #[test]
    fn trimmed_parameter_curves_on_neighboring_tori_are_drawable() -> Result<()> {
        let xt = include_bytes!("../../../corpus/automate-smoke/220296.x_t");
        let view = raw_wire(xt, None)?;
        assert_eq!(view.missing_edges, 0);
        assert_eq!(view.bodies, 1);
        assert!(!view.lines.is_empty());
        assert!(view.lines.iter().all(|i| *i < view.positions.len() / 3));
        Ok(())
    }

    #[test]
    fn xt_face_fallback_covers_original_trims_without_claiming_a_solid() -> Result<()> {
        for (xt, expected) in [
            (
                &include_bytes!("../../../corpus/automate-smoke/171.x_t")[..],
                32,
            ),
            (
                &include_bytes!("../../../corpus/automate-smoke/351211.x_t")[..],
                4,
            ),
            (
                &include_bytes!("../../../corpus/automate-smoke/220296.x_t")[..],
                30,
            ),
        ] {
            let scene = display(xt)?;
            assert_eq!(scene.kind, "xt-display");
            assert!(!scene.checked);
            assert_eq!(scene.missing_edges, 0);
            assert_eq!(scene.meshed_bodies, scene.bodies);
            let info = scene
                .face_mesh
                .ok_or_else(|| Error::degenerate("no XT coverage"))?;
            assert_eq!(info.source_faces, expected);
            assert_eq!(info.meshed_faces, expected);
            assert_eq!(info.interpolated_faces, 0);
            assert_eq!(info.unpaired_edges, 0);
            let (triangles, tail) = scene.triangles.as_chunks::<3>();
            assert!(tail.is_empty());
            assert!(!triangles.is_empty());
            assert!(paired(triangles));
            assert!(
                scene
                    .triangles
                    .iter()
                    .all(|i| *i < scene.positions.len() / 3)
            );
        }
        Ok(())
    }

    #[test]
    fn original_xt_charts_and_intersections_are_display_only() -> Result<()> {
        for xt in [
            &include_bytes!("../../../corpus/automate-smoke/171.x_t")[..],
            &include_bytes!("../../../corpus/automate-smoke/351211.x_t")[..],
        ] {
            let scene = preview(xt)?;
            assert_eq!(scene.schema, "SCH_3200170_32001_13006");
            assert_eq!(scene.kind, "xt-wire");
            assert!(!scene.checked);
            assert!(scene.diagnostic.is_some());
            assert_eq!(scene.missing_edges, 0);
            assert!(!scene.lines.is_empty());
            assert!(scene.lines.iter().all(|i| *i < scene.positions.len() / 3));
            assert!(preview(&xt[..xt.len() / 2]).is_err());
        }
        Ok(())
    }
}
