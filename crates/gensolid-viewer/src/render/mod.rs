//! Indexed, instanced CAD renderer. Only the camera changes during an orbit.
//! All GPU geometry is derived output; it never supplies modelling topology.

mod geometry;
mod stage;

use std::collections::HashSet;

use crate::scene::Scene;
use gensolid_core::{Error, ErrorCode, Result};
use stage::{Placement, Stage};

/// Depth attachment format. Clear to 1.0 at the start of the geometry pass.
pub const DEPTH_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Depth32Float;

type Camera = [[f32; 4]; 7];

/// Desktop viewer pipelines and the currently uploaded assembly.
pub struct Renderer {
    surfaces: wgpu::RenderPipeline,
    lines: wgpu::RenderPipeline,
    camera: wgpu::Buffer,
    group: wgpu::BindGroup,
    gamma: bool,
    stage: Option<Stage>,
}

impl Renderer {
    /// Match the color target and sample count of the host's geometry pass.
    pub fn new(device: &wgpu::Device, format: wgpu::TextureFormat, samples: u32) -> Self {
        let shader = device.create_shader_module(wgpu::include_wgsl!("cad.wgsl"));
        let camera = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("CAD camera"),
            size: size_of::<Camera>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let bindings = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("CAD camera"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX_FRAGMENT,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Uniform,
                    has_dynamic_offset: false,
                    min_binding_size: wgpu::BufferSize::new(camera.size()),
                },
                count: None,
            }],
        });
        let group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("CAD camera"),
            layout: &bindings,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: camera.as_entire_binding(),
            }],
        });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("CAD pipeline layout"),
            bind_group_layouts: &[&bindings],
            push_constant_ranges: &[],
        });

        let pipeline = |lines: bool| {
            let name = if lines { "edges" } else { "surfaces" };
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(name),
                layout: Some(&layout),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some("project"),
                    compilation_options: Default::default(),
                    buffers: &[
                        wgpu::VertexBufferLayout {
                            array_stride: size_of::<geometry::Vertex>() as u64,
                            step_mode: wgpu::VertexStepMode::Vertex,
                            attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Snorm16x2],
                        },
                        wgpu::VertexBufferLayout {
                            array_stride: size_of::<Placement>() as u64,
                            step_mode: wgpu::VertexStepMode::Instance,
                            attributes: &wgpu::vertex_attr_array![
                                2 => Float32x4, 3 => Float32x4, 4 => Float32x4, 5 => Unorm8x4
                            ],
                        },
                    ],
                },
                primitive: wgpu::PrimitiveState {
                    topology: if lines {
                        wgpu::PrimitiveTopology::LineList
                    } else {
                        wgpu::PrimitiveTopology::TriangleList
                    },
                    ..Default::default()
                },
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: DEPTH_FORMAT,
                    depth_write_enabled: true,
                    depth_compare: wgpu::CompareFunction::LessEqual,
                    stencil: Default::default(),
                    // Push filled primitives back slightly so their own source
                    // edges survive the depth test without showing hidden edges.
                    bias: if lines {
                        Default::default()
                    } else {
                        wgpu::DepthBiasState {
                            constant: 2,
                            slope_scale: 1.0,
                            clamp: 0.0,
                        }
                    },
                }),
                multisample: wgpu::MultisampleState {
                    count: samples,
                    ..Default::default()
                },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some(name),
                    compilation_options: Default::default(),
                    targets: &[Some(format.into())],
                }),
                multiview: None,
                cache: None,
            })
        };
        Self {
            surfaces: pipeline(false),
            lines: pipeline(true),
            camera,
            group,
            gamma: !format.is_srgb(),
            stage: None,
        }
    }

    /// Upload immutable prototypes. On invalid geometry the old scene stays live.
    /// Call [Self::update_instances] once to populate the initial visibility list.
    pub fn set_scene(&mut self, device: &wgpu::Device, scene: &Scene) -> Result<()> {
        // A replacement briefly keeps two scenes resident. A per-buffer size
        // check alone cannot predict whether the device can allocate both.
        device.push_error_scope(wgpu::ErrorFilter::OutOfMemory);
        let next = Stage::upload(device, scene);
        if let Some(error) = pollster::block_on(device.pop_error_scope()) {
            return Err(Error::new(ErrorCode::CapacityExceeded, error.to_string()));
        }
        self.stage = Some(next?);
        Ok(())
    }

    /// Refresh placements after changes to selection or visibility in this scene.
    pub fn update_instances(
        &mut self,
        queue: &wgpu::Queue,
        scene: &Scene,
        selected: Option<usize>,
        hidden: &HashSet<usize>,
    ) {
        if let Some(stage) = &mut self.stage {
            stage.update(queue, scene, selected, hidden);
        }
    }

    /// Draw in the current viewport using a column-major orthographic transform
    /// relative to the assembly centre. Wire-only parts remain visible in solid mode.
    pub fn draw(
        &self,
        queue: &wgpu::Queue,
        pass: &mut wgpu::RenderPass<'_>,
        clip_from_scene: [[f32; 4]; 4],
        solid: bool,
        edges: bool,
    ) {
        let Some(stage) = &self.stage else { return };
        let mut camera: Camera = [[0.0; 4]; 7];
        camera[..4].copy_from_slice(&clip_from_scene);
        // Unit rows remove viewport aspect and zoom from the lighting frame.
        for (i, row) in camera[4..].iter_mut().enumerate() {
            let [x, y, z, _] = clip_from_scene.map(|column| column[i]);
            let norm = x.hypot(y).hypot(z);
            if norm.is_normal() {
                let scale = if i == 2 { -norm } else { norm };
                *row = [x / scale, y / scale, z / scale, 0.0];
            }
        }
        camera[4][3] = if self.gamma { 1.0 } else { 0.0 };
        queue.write_buffer(&self.camera, 0, bytemuck::bytes_of(&camera));
        pass.set_bind_group(0, &self.group, &[]);
        if solid {
            pass.set_pipeline(&self.surfaces);
            stage.draw(pass, false, false);
        }
        if edges || solid {
            pass.set_pipeline(&self.lines);
            stage.draw(pass, true, !edges);
        }
    }
}
