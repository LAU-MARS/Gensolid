//! Output-only meshing of actual XT face trims. This API never creates an
//! unchecked B-rep, edits source topology, or passes triangles to modelling.
mod caps;
mod chart;
mod refine;
mod uv;

use chart::{Patch, orient};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Aabb, Frame, Point2, Point3, Sign, orient2d};
use gensolid_xt::preview::topology::{FaceBoundary, read_faces};
use std::collections::{HashMap, HashSet};

type Tri = [usize; 3];
type Boundary = Vec<Vec<usize>>;
fn sides([a, b, c]: Tri) -> [(usize, usize); 3] {
    [(a, b), (b, c), (c, a)]
}
fn edge(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}
#[derive(Clone, Copy)]
struct Sample {
    id: usize,
    p: Point2,
}

/// Rendering data with independent source coverage and incidence diagnostics.
#[derive(Debug)]
pub struct DisplayMesh {
    /// Model-space positions for both the mesh and its outline.
    pub points: Vec<Point3>,
    /// Directed sample pairs on the original edges, without triangulation diagonals.
    pub lines: Vec<usize>,
    /// Oriented triangle indices.
    pub triangles: Vec<[usize; 3]>,
    /// Source faces visited.
    pub faces: usize,
    /// Source node IDs of faces whose trim could not be triangulated.
    pub missing: Vec<u32>,
    /// Number of faces interpolated from their 3D boundaries.
    pub interpolated: usize,
    /// Triangle edges without a unique reversed mate.
    pub unpaired: usize,
    /// Source body count.
    pub bodies: usize,
    /// Original XT schema key.
    pub schema: String,
}

fn plane_chart(face: &FaceBoundary, points: &[Point3]) -> Option<Vec<Tri>> {
    // A far-away XT frame origin can lose bits on tiny planar trims.
    // Rebase locally only for a known plane. Never span an unsupported
    // curved face with triangles interpolated from its outline.
    let gensolid_xt::preview::surface::SurfaceHint::Plane(plane) = face.surface else {
        return None;
    };
    let origin = points[*face.loops.first()?.first()?];
    let prec = Precision::DEFAULT;
    let frame = Frame::from_axis(origin, plane.z(), &prec).ok()?;
    let mut rings = Vec::new();
    for ring in &face.loops {
        let mut samples = Vec::new();
        for &id in ring {
            let q = frame.to_local(points[id]);
            if q.z.abs() > prec.linear() {
                return None;
            }
            samples.push(Sample {
                id,
                p: Point2::new(q.x, q.y),
            });
        }
        rings.push(samples);
    }
    let mut tris = Patch::triangulate(&rings, [1.; 2])?.global();
    orient(&mut tris, &face.loops).then_some(tris)
}

fn inspect(points: &[Point3], tris: &[Tri]) -> Result<usize> {
    let mut counts = HashMap::new();
    let mut unique = HashSet::new();
    for &t in tris {
        let mut key = t;
        key.sort_unstable();
        if !unique.insert(key) {
            return Err(Error::degenerate("duplicate XT display triangle"));
        }
        let [a, b, c] = t.map(|i| points[i]);
        if ![a, b, c].into_iter().all(|p| p.is_finite()) {
            return Err(Error::invalid_argument("invalid XT display position"));
        }
        let projected = |p: Point3| {
            [
                Point2::new(p.x, p.y),
                Point2::new(p.y, p.z),
                Point2::new(p.z, p.x),
            ]
        };
        let [p, q, r] = [a, b, c].map(projected);
        if !(0..3).any(|i| {
            matches!(
                orient2d(p[i], q[i], r[i]),
                Some(Sign::Positive | Sign::Negative)
            )
        }) {
            return Err(Error::degenerate("collinear XT display triangle"));
        }
        for (a, b) in sides(t) {
            counts.entry(edge(a, b)).or_insert([0u32; 2])[usize::from(a > b)] += 1;
        }
    }
    Ok(counts.values().filter(|&&c| c != [1, 1]).count())
}

/// Read and triangulate the face loops of the original transmit file.
/// Reports uncovered faces explicitly, independently of the validity checker.
pub fn read_display_mesh(data: &[u8]) -> Result<DisplayMesh> {
    let input = read_faces(data)?;
    if input.faces.is_empty() {
        return Err(Error::unsupported("no XT faces"));
    }
    let mut mesh = DisplayMesh {
        points: input.points,
        lines: input.lines,
        triangles: Vec::new(),
        missing: Vec::new(),
        faces: input.faces.len(),
        interpolated: 0,
        unpaired: 0,
        bodies: input.bodies,
        schema: input.schema,
    };
    let size =
        Aabb::from_points(mesh.points.iter().copied()).map_or(0., |bb| bb.diagonal().length());
    let chord = (size / 720.).max(Precision::DEFAULT.linear() * 64.);
    let boundary_count = mesh.points.len();
    let mut planes = HashMap::new();
    for face in &input.faces {
        if let gensolid_xt::preview::surface::SurfaceHint::Plane(frame) = face.surface {
            for ring in &face.loops {
                for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                    planes.insert(edge(a, b), frame);
                }
            }
        }
    }
    let mut occupied = mesh
        .lines
        .as_chunks::<2>()
        .0
        .iter()
        .map(|e| edge(e[0], e[1]))
        .collect();
    for mut face in input.faces {
        let saved = mesh.points.len();
        let mut interpolated = false;
        let cap = caps::perforated_cone(&face, &mut mesh.points, chord)
            .or_else(|| caps::apex(&face, &mut mesh.points))
            .or_else(|| caps::sphere(&face, &mut mesh.points, chord));
        if cap.is_none() {
            mesh.points.truncate(saved);
        }
        face.loops.retain(|r| r.len() > 1);
        let tris = cap
            .or_else(|| {
                uv::project(&face, &mesh.points).and_then(|mut patch| {
                    if face.surface.kind() != 50 {
                        patch.support_trims(&mut mesh.points, &face, &planes);
                        patch.refine(&mut mesh.points, &face.loops, chord, |p| {
                            face.surface.eval(p)
                        })?;
                    } else {
                        patch.stabilize_plane(&mut mesh.points, &face);
                    }
                    if face.surface.kind() == 56
                        && let Some(score) = refine::quality(&patch, &mesh.points)
                        && score.is_sign_negative()
                    {
                        let previous = mesh.points.split_off(saved);
                        if let Some(tris) = uv::blend_better(&face, &mut mesh.points, chord, score)
                        {
                            return Some(tris);
                        }
                        mesh.points.extend(previous);
                    }
                    let mut tris = patch.global();
                    orient(&mut tris, &face.loops).then_some(tris)
                })
            })
            .or_else(|| {
                mesh.points.truncate(saved);
                caps::sector(&face, &mut mesh.points)
            })
            .or_else(|| {
                mesh.points.truncate(saved);
                caps::polar(&face, &mut mesh.points, chord)
            })
            .or_else(|| {
                mesh.points.truncate(saved);
                uv::blend_better(&face, &mut mesh.points, chord, f64::NEG_INFINITY)
            })
            .or_else(|| {
                mesh.points.truncate(saved);
                interpolated = true;
                plane_chart(&face, &mesh.points)
            });
        if let Some(t) = tris {
            let t = refine::separate(
                t,
                &mut mesh.points,
                &face,
                &mut occupied,
                boundary_count,
                chord,
            );
            mesh.interpolated += usize::from(interpolated);
            mesh.triangles.extend(t);
        } else {
            mesh.missing.push(face.id);
        }
    }
    mesh.unpaired = inspect(&mesh.points, &mesh.triangles)?;
    Ok(mesh)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_xt::preview::surface::SurfaceHint;
    use std::f64::consts::{PI, TAU};

    #[test]
    fn torus_keeps_the_long_bend_specified_by_the_directed_loops() -> Result<()> {
        let face = FaceBoundary {
            id: 1,
            surface: SurfaceHint::Torus(Frame::WORLD, 4., 1.),
            loops: vec![(0..40).collect(), (40..80).rev().collect()],
            reversed: false,
        };
        let mut points = Vec::new();
        for u in [0., -1.25 * PI] {
            for i in 0..40 {
                let uv = Point2::new(u, TAU * f64::from(i) / 40.);
                points.push(
                    face.surface
                        .eval(uv)
                        .ok_or_else(|| Error::degenerate("torus"))?,
                );
            }
        }
        let patch = uv::project(&face, &points).ok_or_else(|| Error::degenerate("torus chart"))?;
        let (lo, hi) = chart::bounds(&patch.samples);
        assert!((hi.x - lo.x - 1.25 * PI).abs() <= Precision::DEFAULT.angular());
        Ok(())
    }

    #[test]
    fn small_hole_near_south_pole_keeps_the_north_hemisphere() -> Result<()> {
        let n = 48;
        let face = FaceBoundary {
            id: 1,
            surface: SurfaceHint::Sphere(Frame::WORLD, 1.),
            loops: vec![(0..n).collect()],
            reversed: false,
        };
        let z = -0.99_f64;
        let radius = (1. - z * z).sqrt();
        let mut points = (0..n)
            .map(|i| {
                let (s, c) = (TAU * i as f64 / n as f64).sin_cos();
                Point3::new(c * radius, s * radius, z)
            })
            .collect::<Vec<_>>();
        let tris = caps::sphere(&face, &mut points, 1. / 720.)
            .ok_or_else(|| Error::degenerate("sphere chart"))?;
        assert_eq!(inspect(&points, &tris)?, n);
        let area = tris
            .iter()
            .map(|&t| {
                let [a, b, c] = t.map(|i| points[i]);
                (b - a).cross(c - a).length() * 0.5
            })
            .sum::<f64>();
        let exact = TAU * (1. - z);
        assert!((area - exact).abs() < exact / n as f64);
        Ok(())
    }

    #[test]
    fn horn_torus_uses_a_shared_pole_for_both_meridians() -> Result<()> {
        let surface = SurfaceHint::Torus(Frame::WORLD, 1., 1.);
        let mut points = vec![Point3::ORIGIN];
        let mut ring = Vec::new();
        for (u, sign, n) in [(0., 1., 20), (-PI / 3., -1., 22)] {
            ring.push(0);
            for j in 1..n {
                let v = sign * (TAU * f64::from(j) / f64::from(n) - PI);
                ring.push(points.len());
                points.push(
                    surface
                        .eval(Point2::new(u, v))
                        .ok_or_else(|| Error::degenerate("meridian"))?,
                );
            }
        }
        let n = ring.len();
        let face = FaceBoundary {
            id: 1,
            surface,
            loops: vec![ring],
            reversed: false,
        };
        let tris =
            caps::sector(&face, &mut points).ok_or_else(|| Error::degenerate("torus sector"))?;
        assert_eq!(inspect(&points, &tris)?, n);
        assert!(points.len() > n);
        assert!(
            points
                .iter()
                .all(|q| q.y <= Precision::DEFAULT.linear() && q.x >= -Precision::DEFAULT.linear())
        );
        Ok(())
    }

    #[test]
    fn perforated_cone_retains_the_original_tip_and_the_hole() -> Result<()> {
        let mut points = vec![Point3::ORIGIN];
        let mut loops = vec![vec![0]];
        for (cx, r, sign) in [(0., 1., 1.), (0.5, 0.125, -1.)] {
            let start = points.len();
            for i in 0..32 {
                let (s, c) = (sign * TAU * f64::from(i) / 32.).sin_cos();
                let (x, y) = (cx + r * c, r * s);
                points.push(Point3::new(x, y, x.hypot(y)));
            }
            loops.push((start..points.len()).collect());
        }
        let mut face = FaceBoundary {
            id: 1,
            surface: SurfaceHint::Cone(Frame::WORLD, 0., 1.),
            loops,
            reversed: false,
        };
        let tris = caps::perforated_cone(&face, &mut points, 1. / 720.)
            .ok_or_else(|| Error::degenerate("perforated cone"))?;
        assert_eq!(inspect(&points, &tris)?, 64);
        assert!(tris.iter().any(|t| t.contains(&0)));
        face.surface = SurfaceHint::Unknown(809);
        assert!(plane_chart(&face, &points).is_none());
        Ok(())
    }

    #[test]
    fn original_rolling_contacts_have_consistent_interior_normals() -> Result<()> {
        let xt = include_bytes!("../../../corpus/automate-smoke/171.x_t");
        let mesh = read_display_mesh(xt)?;
        assert!(mesh.missing.is_empty());
        assert_eq!(mesh.unpaired, 0);
        let trim: HashSet<_> = mesh
            .lines
            .as_chunks::<2>()
            .0
            .iter()
            .map(|&[a, b]| edge(a, b))
            .collect();
        let mut normals = HashMap::new();
        let mut pairs = 0;
        for &tri in &mesh.triangles {
            let [a, b, c] = tri.map(|i| mesh.points[i]);
            let n = (b - a).cross(c - a);
            for (i, j) in sides(tri) {
                if trim.contains(&edge(i, j)) {
                    continue;
                }
                if let Some(m) = normals.remove(&(j, i)) {
                    assert!(n.dot(m).is_sign_positive());
                    pairs += 1;
                } else {
                    normals.insert((i, j), n);
                }
            }
        }
        assert!(normals.is_empty() && pairs > 0);
        Ok(())
    }

    #[test]
    fn planar_fan_retains_each_boundary_segment_and_adds_support() -> Result<()> {
        let u = Precision::DEFAULT.linear();
        let mut points = vec![
            Point3::ORIGIN,
            Point3::new(1., 0., 0.),
            Point3::new(1. + 64. * u, u * 0.5, 0.),
            Point3::new(1. + 80. * u, u * 0.25, 0.),
            Point3::new(2., 0., 0.),
            Point3::new(2., 1., 0.),
            Point3::new(0., 1., 0.),
        ];
        let n = points.len();
        let face = FaceBoundary {
            id: 1,
            surface: SurfaceHint::Plane(Frame::WORLD),
            loops: vec![(0..n).collect()],
            reversed: false,
        };
        let mut patch =
            uv::project(&face, &points).ok_or_else(|| Error::degenerate("plane chart"))?;
        // Supply the long, shallow fan explicitly. Delaunay may choose
        // the other diagonal here and leave no sliver to test.
        patch.tris = vec![[0, 1, 2], [0, 2, 6], [2, 3, 6], [3, 4, 5], [3, 5, 6]];
        assert!(orient(&mut patch.global(), &face.loops));
        patch.stabilize_plane(&mut points, &face);
        assert!(points.len() > n);
        let mut tris = patch.global();
        assert!(orient(&mut tris, &face.loops));
        assert_eq!(inspect(&points, &tris)?, n);
        Ok(())
    }

    #[test]
    fn display_rejects_duplicate_and_collinear_triangles() {
        let points = [
            Point3::ORIGIN,
            Point3::new(1., 0., 0.),
            Point3::new(2., 0., 0.),
            Point3::new(0., 1., 0.),
        ];
        assert!(inspect(&points, &[[0, 1, 2]]).is_err());
        assert!(inspect(&points, &[[0, 1, 3], [3, 1, 0]]).is_err());
    }
}
