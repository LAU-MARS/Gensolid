//! Immutable geometry pages and one compact stream of visible placements.
use std::{collections::HashSet, ops::Range};

use gensolid_core::{Error, ErrorCode, Result};
use gensolid_math::{Frame, Point3};
use wgpu::util::DeviceExt;

use super::geometry::{Vertex, center, pack};
use crate::scene::Scene;

// Three Float32x4 affine rows and a single Unorm8x4 for RGB and selection.
pub(super) type Placement = [u32; 13];

const PALETTE: [[u8; 3]; 6] = [
    [149, 186, 208],
    [111, 147, 170],
    [186, 204, 218],
    [212, 170, 108],
    [111, 175, 184],
    [160, 175, 191],
];

fn rows(frame: Frame, pivot: Point3, origin: Point3) -> [f32; 12] {
    let (x, y, z) = (frame.x(), frame.y(), frame.z());
    let t = frame.to_world(pivot.to_vec()) - origin;
    [x.x, y.x, z.x, t.x, x.y, y.y, z.y, t.y, x.z, y.z, z.z, t.z].map(|v| v as f32)
}

struct Batch {
    pivot: Point3,
    color: [u8; 3],
    occurrences: Vec<usize>,
    visible: Range<u32>,
    base: i32,
    faces: Range<u32>,
    lines: Range<u32>,
}

struct Page {
    vertices: wgpu::Buffer,
    indices: wgpu::Buffer,
    batches: Vec<Batch>,
}

// Several small prototypes share a single allocation and buffer binding.
// End the page before either buffer crosses the staging budget. A single
// larger prototype is allowed if it fits the adapter's buffer size limit.
#[derive(Default)]
struct Builder {
    vertices: Vec<Vertex>,
    indices: Vec<u32>,
    batches: Vec<Batch>,
}

impl Builder {
    fn flush(&mut self, device: &wgpu::Device, pages: &mut Vec<Page>) {
        if self.batches.is_empty() {
            return;
        }
        let buffer = |name, contents, usage| {
            device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some(name),
                contents,
                usage,
            })
        };
        pages.push(Page {
            vertices: buffer(
                "Local positions and normals",
                bytemuck::cast_slice(&self.vertices),
                wgpu::BufferUsages::VERTEX,
            ),
            indices: buffer(
                "Faces and CAD edges",
                bytemuck::cast_slice(&self.indices),
                wgpu::BufferUsages::INDEX,
            ),
            batches: std::mem::take(&mut self.batches),
        });
        self.vertices = Vec::new();
        self.indices = Vec::new();
    }
}

pub(super) struct Stage {
    pages: Vec<Page>,
    placements: Vec<Placement>,
    instances: wgpu::Buffer,
    origin: Point3,
}

impl Stage {
    pub fn upload(device: &wgpu::Device, scene: &Scene) -> Result<Self> {
        let origin = center(scene.bounds);
        let limit = device.limits().max_buffer_size;
        let target = limit.min(32 * 1024 * 1024);
        let count = scene.occurrences.len();
        let size = (count as u64).saturating_mul(size_of::<Placement>() as u64);
        if count == 0 || !origin.is_finite() {
            return Err(Error::invalid_argument("empty or invalid display scene"));
        }
        if count > u32::MAX as usize || size > limit {
            return Err(Error::new(
                ErrorCode::CapacityExceeded,
                "instance buffer too large",
            ));
        }
        let mut uses = vec![Vec::new(); scene.prototypes.len()];
        for (id, occurrence) in scene.occurrences.iter().enumerate() {
            let group = uses
                .get_mut(occurrence.prototype)
                .ok_or_else(|| Error::invalid_argument("invalid prototype reference"))?;
            group.push(id);
        }
        let mut pages = Vec::new();
        let mut page = Builder::default();
        for (id, (prototype, occurrences)) in scene.prototypes.iter().zip(uses).enumerate() {
            if occurrences.is_empty() {
                continue;
            }
            let pivot = center(prototype.mesh.bounds);
            let color = prototype.color.map_or(PALETTE[id % PALETTE.len()], |rgb| {
                rgb.map(|channel| (channel * 255.0).round() as u8)
            });
            for &i in &occurrences {
                let frame = scene.occurrences[i].transform;
                if !rows(frame, pivot, origin).iter().all(|x| x.is_finite()) {
                    return Err(Error::invalid_argument("unrepresentable display transform"));
                }
            }
            let packed = pack(&prototype.mesh, limit)?;
            if (page.vertices.len() + packed.vertices.len()) as u64 * size_of::<Vertex>() as u64
                > target
                || (page.indices.len() + packed.indices.len()) as u64 * 4 > target
            {
                page.flush(device, &mut pages);
            }
            let base = page.vertices.len() as i32;
            let start = page.indices.len() as u32;
            let mid = start + packed.face_count;
            if page.batches.is_empty() {
                // A large standalone part can be uploaded from its existing
                // staging allocation without duplicating either array.
                page.vertices = packed.vertices;
                page.indices = packed.indices;
            } else {
                page.vertices.extend(packed.vertices);
                page.indices.extend(packed.indices);
            }
            page.batches.push(Batch {
                pivot,
                color,
                occurrences,
                visible: 0..0,
                base,
                faces: start..mid,
                lines: mid..page.indices.len() as u32,
            });
        }
        page.flush(device, &mut pages);
        let instances = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("Visible CAD instances"),
            size,
            usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        Ok(Self {
            pages,
            instances,
            placements: Vec::with_capacity(count),
            origin,
        })
    }

    pub fn update(
        &mut self,
        queue: &wgpu::Queue,
        scene: &Scene,
        selected: Option<usize>,
        hidden: &HashSet<usize>,
    ) {
        self.placements.clear();
        for batch in self.pages.iter_mut().flat_map(|page| &mut page.batches) {
            let start = self.placements.len() as u32;
            for &id in &batch.occurrences {
                if hidden.contains(&id) {
                    continue;
                }
                if let Some(occurrence) = scene.occurrences.get(id) {
                    let pose = rows(occurrence.transform, batch.pivot, self.origin);
                    let [r, g, b] = batch.color;
                    let picked = if selected == Some(id) { 255 } else { 0 };
                    let mut placement = [0; 13];
                    placement[..12].copy_from_slice(&pose.map(f32::to_bits));
                    placement[12] = u32::from_ne_bytes([r, g, b, picked]);
                    self.placements.push(placement);
                }
            }
            batch.visible = start..self.placements.len() as u32;
        }
        if !self.placements.is_empty() {
            queue.write_buffer(&self.instances, 0, bytemuck::cast_slice(&self.placements));
        }
    }

    pub fn draw(&self, pass: &mut wgpu::RenderPass<'_>, lines: bool, wire_fallback_only: bool) {
        pass.set_vertex_buffer(1, self.instances.slice(..));
        for page in &self.pages {
            pass.set_vertex_buffer(0, page.vertices.slice(..));
            pass.set_index_buffer(page.indices.slice(..), wgpu::IndexFormat::Uint32);
            for batch in &page.batches {
                if batch.visible.is_empty() || (wire_fallback_only && !batch.faces.is_empty()) {
                    continue;
                }
                let range = if lines { &batch.lines } else { &batch.faces };
                if !range.is_empty() {
                    pass.draw_indexed(range.clone(), batch.base, batch.visible.clone());
                }
            }
        }
    }
}
