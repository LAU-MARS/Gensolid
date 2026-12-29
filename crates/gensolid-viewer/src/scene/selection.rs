//! Click selection on display triangles only. No B-rep inference or mutation.

use super::Scene;
use gensolid_math::{Point2, Point3, Sign, Vec3, orient2d};
use std::collections::HashSet;

/// Pick the nearest visible occurrence at a normalized screen point (Y up).
/// The column-major orthographic transform takes scene-centered coordinates
/// and maps depth into [0, 1], with zero at the near plane.
pub fn pick(
    scene: &Scene,
    hidden: &HashSet<usize>,
    clip_from_scene: [[f32; 4]; 4],
    ndc: [f64; 2],
) -> Option<usize> {
    if !ndc.iter().all(|v| (-1.0..=1.0).contains(v)) {
        return None;
    }
    let center = scene.bounds.min() + scene.bounds.diagonal() * 0.5;
    let rows = [0, 1, 2].map(|i| {
        let [x, y, z, offset] = clip_from_scene.map(|column| f64::from(column[i]));
        (Vec3::new(x, y, z), offset)
    });
    let mut best = 1.0;
    let mut hit = None;
    for (id, placement) in scene.occurrences.iter().enumerate() {
        if hidden.contains(&id) {
            continue;
        }
        let Some(prototype) = scene.prototypes.get(placement.prototype) else {
            continue;
        };
        let mesh = &prototype.mesh;
        let frame = placement.transform;
        let half = mesh.bounds.diagonal() * 0.5;
        let pivot = mesh.bounds.min() + half;
        let origin = frame.to_world(pivot.to_vec()) - center;
        // Project the local box along each camera axis without transforming
        // all its corners. Retain the same local rows for the narrow phase.
        let [(x, cx, rx), (y, cy, ry), (z, cz, rz)] = rows.map(|(axis, shift)| {
            let v = Vec3::new(
                axis.dot(frame.x()),
                axis.dot(frame.y()),
                axis.dot(frame.z()),
            );
            let radius = Vec3::new(v.x.abs(), v.y.abs(), v.z.abs()).dot(half);
            (v, axis.dot(origin) + shift, radius)
        });
        if (ndc[0] - cx).abs() > rx || (ndc[1] - cy).abs() > ry || cz - rz > best || cz + rz < 0.0 {
            continue;
        }
        let project = |index: u32| {
            let p = *mesh.positions.get(index as usize)? - pivot;
            Some(Point3::new(x.dot(p) + cx, y.dot(p) + cy, z.dot(p) + cz))
        };
        let cursor = Point2::new(ndc[0], ndc[1]);
        for triangle in &mesh.triangles {
            let [Some(a), Some(b), Some(c)] = triangle.map(project) else {
                continue;
            };
            if let Some(depth) = depth_at([a, b, c], cursor)
                && (0.0..=best).contains(&depth)
            {
                best = depth;
                hit = Some(id);
            }
        }
    }
    hit
}

// Both triangle windings are visible. Use signed edge predicates for inclusion,
// then interpolate the displayed depth with the projected barycentric weights.
fn depth_at(points: [Point3; 3], cursor: Point2) -> Option<f64> {
    let [a, b, c] = points.map(|p| Point2::new(p.x, p.y));
    let side = orient2d(a, b, c)?;
    if side == Sign::Zero {
        return None;
    }
    let mut sum = 0.0;
    let mut depth = 0.0;
    for ((p, q), vertex) in [(b, c), (c, a), (a, b)].into_iter().zip(points) {
        let sign = orient2d(p, q, cursor)?;
        if sign != Sign::Zero && sign != side {
            return None;
        }
        let (u, v) = (p - cursor, q - cursor);
        let weight = (u.x * v.y - u.y * v.x).abs();
        sum += weight;
        depth += vertex.z * weight;
    }
    let z = depth / sum;
    z.is_finite().then_some(z)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scene::{Mesh, Occurrence, Prototype};
    use gensolid_core::{Precision, Result};
    use gensolid_math::Frame;

    #[test]
    fn picking_respects_depth_visibility_and_the_triangle_outline() -> Result<()> {
        let mesh = Mesh::new(
            vec![
                Point3::ORIGIN,
                Point3::new(2., 0., 0.),
                Point3::new(0., 2., 0.),
            ],
            vec![[0, 2, 1]],
            vec![],
        )?;
        let placed = |z| -> Result<Occurrence> {
            Ok(Occurrence {
                prototype: 0,
                transform: Frame::new(
                    Point3::new(15., 9., z),
                    Vec3::Z,
                    Vec3::Y,
                    &Precision::DEFAULT,
                )?,
                name: String::new(),
                root: 1,
                path: vec![],
            })
        };
        let scene = Scene::new(
            vec![Prototype {
                item: 1,
                color: None,
                mesh,
            }],
            vec![placed(2.)?, placed(0.)?],
        )?;
        let clip = [
            [0.5, 0., 0., 0.],
            [0., 0.5, 0., 0.],
            [0., 0., -0.25, 0.],
            [0.25, 0., 0.5, 1.],
        ];
        let mut hidden = HashSet::new();
        let cursor = [0.5, -0.25];
        assert_eq!(pick(&scene, &hidden, clip, cursor), Some(0));
        assert_eq!(pick(&scene, &hidden, clip, [0., 0.25]), None);
        hidden.insert(0);
        assert_eq!(pick(&scene, &hidden, clip, cursor), Some(1));
        hidden.insert(1);
        assert_eq!(pick(&scene, &hidden, clip, cursor), None);
        Ok(())
    }
}
