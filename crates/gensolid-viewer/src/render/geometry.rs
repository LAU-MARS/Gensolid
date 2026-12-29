//! Split only the *display* normals at sharp creases. Keep all original
//! positions at their original indices so source edges remain drawable.

use crate::scene::Mesh;
use gensolid_core::{Error, ErrorCode, Precision, Result};
use gensolid_math::{Aabb, Point3, Vec3};

// Float32x3 position followed by a Snorm16x2 octahedral normal.
pub(super) type Vertex = [u32; 4];

pub(super) fn center(bounds: Aabb) -> Point3 {
    bounds.min() + bounds.diagonal() * 0.5
}

fn encode_normal(n: Vec3) -> u32 {
    let scale = n.x.abs() + n.y.abs() + n.z.abs();
    if !(scale.is_normal() || scale.is_subnormal()) {
        return 0;
    }
    let x = n.x / scale;
    let y = n.y / scale;
    let (u, v) = if n.z.is_sign_negative() {
        ((1.0 - y.abs()).copysign(x), (1.0 - x.abs()).copysign(y))
    } else {
        (x, y)
    };
    let quantize = |a: f64| (a * f64::from(i16::MAX)).round() as i16;
    bytemuck::cast([quantize(u), quantize(v)])
}

fn root(parent: &mut [u32], mut i: usize) -> usize {
    while parent[i] as usize != i {
        parent[i] = parent[parent[i] as usize];
        i = parent[i] as usize;
    }
    i
}

fn next(i: usize) -> usize {
    if i % 3 == 2 { i - 2 } else { i + 1 }
}

// Index by triangle corner. Only an oppositely oriented manifold pair can
// connect the two fans; merely sharing a vertex is insufficient.
fn fans(ids: &[u32], normals: &[Vec3]) -> Vec<u32> {
    let mut parent: Vec<_> = (0..ids.len() as u32).collect();
    let mut edges = Vec::with_capacity(ids.len());
    for (i, &a) in ids.iter().enumerate() {
        let b = ids[next(i)];
        edges.push([a.min(b), a.max(b), i as u32]);
    }
    edges.sort_unstable();
    let paired = || {
        edges.chunk_by(|a, b| a[..2] == b[..2]).filter_map(|e| {
            let [a, b] = e else { return None };
            let (i, j) = (a[2] as usize, b[2] as usize);
            (a[0] != a[1] && ids[i] == ids[next(j)]).then_some((i, j))
        })
    };
    // A lighting style shared with the WebGL preview, never a B-rep decision.
    let crease = std::f64::consts::FRAC_PI_6.cos();
    let smooth = |i: usize, j: usize| normals[i / 3].dot(normals[j / 3]) >= crease;
    for (i, j) in paired().filter(|&(i, j)| smooth(i, j)) {
        for (a, b) in [(i, next(j)), (j, next(i))] {
            let a = root(&mut parent, a);
            let b = root(&mut parent, b);
            parent[a.max(b)] = a.min(b) as u32;
        }
    }
    for i in 0..parent.len() {
        parent[i] = root(&mut parent, i) as u32;
    }
    // A sharp edge can end in a fan whose smooth side joins both endpoints
    // around the back. Leave those ambiguous corners flat.
    let mut separate = vec![false; ids.len()];
    for (i, j) in paired().filter(|&(i, j)| !smooth(i, j)) {
        for (a, b) in [(i, next(j)), (j, next(i))] {
            if parent[a] == parent[b] {
                separate[parent[a] as usize] = true;
            }
        }
    }
    for (i, id) in parent.iter_mut().enumerate() {
        if separate[*id as usize] {
            *id = i as u32;
        }
    }
    parent
}

pub(super) struct Packed {
    pub vertices: Vec<Vertex>,
    pub indices: Vec<u32>,
    pub face_count: u32,
}

pub(super) fn pack(mesh: &Mesh, limit: u64) -> Result<Packed> {
    let full = || {
        Error::new(
            ErrorCode::CapacityExceeded,
            "prototype exceeds GPU buffer limits",
        )
    };
    let n = mesh.positions.len();
    let count = mesh.triangles.len() as u64 * 3 + mesh.edges.len() as u64 * 2;
    let max_vertices = (limit / size_of::<Vertex>() as u64).min(i32::MAX as u64);
    if n as u64 > max_vertices || count > (limit / 4).min(u32::MAX as u64) {
        return Err(full());
    }
    let ids = mesh.triangles.as_flattened();
    let lines = mesh.edges.as_flattened();
    if count == 0 || ids.iter().chain(lines).any(|&i| i as usize >= n) {
        return Err(Error::invalid_argument(
            "empty mesh or invalid display index",
        ));
    }
    let origin = center(mesh.bounds);
    let mut vertices = Vec::with_capacity(n);
    for &point in &mesh.positions {
        let p = point - origin;
        let xyz = [p.x as f32, p.y as f32, p.z as f32];
        if !xyz.iter().all(|x| x.is_finite()) {
            return Err(Error::invalid_argument("unrepresentable display position"));
        }
        let [x, y, z] = xyz.map(f32::to_bits);
        vertices.push([x, y, z, 0]);
    }
    if ids.is_empty() {
        return Ok(Packed {
            vertices,
            indices: lines.to_vec(),
            face_count: 0,
        });
    }

    // Measure angles using original doubles, before position quantisation.
    let points = |t: [u32; 3]| t.map(|i| mesh.positions[i as usize]);
    let normals: Vec<_> = mesh
        .triangles
        .iter()
        .map(|&t| {
            let [a, b, c] = points(t);
            let raw = (b - a).cross(c - a);
            let length = raw.length();
            if length.is_normal() || length.is_subnormal() {
                raw / length
            } else {
                Vec3::ZERO
            }
        })
        .collect();
    let groups = fans(ids, &normals);
    let mut used = vec![false; n];
    let mut sums = vec![Vec3::ZERO; n];
    let mut indices = Vec::<u32>::with_capacity(count as usize);
    for (face, &triangle) in mesh.triangles.iter().enumerate() {
        let p = points(triangle);
        for k in 0..3 {
            let i = 3 * face + k;
            let group = groups[i] as usize;
            let original = ids[i] as usize;
            let slot = if group != i {
                indices[group] as usize
            } else if std::mem::replace(&mut used[original], true) {
                if vertices.len() as u64 >= max_vertices {
                    return Err(full());
                }
                vertices.push(vertices[original]);
                sums.push(Vec3::ZERO);
                vertices.len() - 1
            } else {
                original
            };
            let a = p[(k + 1) % 3] - p[k];
            let b = p[(k + 2) % 3] - p[k];
            let weight = a.cross(b).length().atan2(a.dot(b));
            sums[slot] += normals[face] * weight;
            indices.push(slot as u32);
        }
    }
    for (vertex, sum) in vertices.iter_mut().zip(sums) {
        vertex[3] = encode_normal(
            sum.normalized(Precision::DEFAULT.angular())
                .unwrap_or(Vec3::Z),
        );
    }
    indices.extend_from_slice(lines);
    Ok(Packed {
        vertices,
        indices,
        face_count: ids.len() as u32,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hinge(last: Point3) -> Result<Mesh> {
        Mesh::new(
            vec![
                Point3::ORIGIN,
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                last,
            ],
            vec![[0, 1, 2], [1, 0, 3]],
            vec![[0, 1], [3, 1]],
        )
    }

    #[test]
    fn crease_splits_only_lighting_vertices() -> Result<()> {
        let flat = hinge(Point3::new(0.0, -1.0, 0.0))?;
        let smooth = pack(&flat, u64::MAX)?;
        assert_eq!(smooth.vertices.len(), 4);
        assert_eq!(&smooth.indices[..6], flat.triangles.as_flattened());

        let sharp = hinge(Point3::new(0.0, 0.0, 1.0))?;
        let packed = pack(&sharp, u64::MAX)?;
        assert_eq!(packed.vertices.len(), 6);
        assert_eq!(&packed.indices[6..], sharp.edges.as_flattened());
        let a = packed.vertices[packed.indices[0] as usize];
        let b = packed.vertices[packed.indices[4] as usize];
        assert_eq!(a[..3], b[..3]);
        assert_eq!(a[3], encode_normal(Vec3::Z));
        assert_eq!(b[3], encode_normal(Vec3::Y));
        // The original vertices fit the budget; their split copies do not.
        assert!(matches!(pack(&sharp, 64), Err(e) if e.code() == ErrorCode::CapacityExceeded));
        Ok(())
    }

    #[test]
    fn wire_positions_are_rebased_before_narrowing() -> Result<()> {
        let far = 2_f64.powi(36);
        let mesh = Mesh::new(
            vec![Point3::new(far, 0.0, 0.0), Point3::new(far + 1.0, 0.0, 0.0)],
            Vec::new(),
            vec![[0, 1]],
        )?;
        let packed = pack(&mesh, u64::MAX)?;
        assert_eq!(packed.face_count, 0);
        assert_eq!(packed.indices, [0, 1]);
        assert_eq!(packed.vertices[0][0], (-0.5_f32).to_bits());
        assert_eq!(packed.vertices[1][0], 0.5_f32.to_bits());
        Ok(())
    }
}
