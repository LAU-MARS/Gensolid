//! Own the native wgpu surface. CAD geometry and egui share the same device.
use super::{metrics::Monitor, ui::Viewport};
use gensolid_core::{Error, ErrorCode, Result};
use gensolid_viewer::render::{DEPTH_FORMAT, Renderer};
use std::sync::Arc;
use winit::window::Window;

struct Targets {
    depth: wgpu::TextureView,
    multisample: Option<wgpu::TextureView>,
}

impl Targets {
    fn new(device: &wgpu::Device, config: &wgpu::SurfaceConfiguration, samples: u32) -> Self {
        let attachment = |label, format| {
            device
                .create_texture(&wgpu::TextureDescriptor {
                    label: Some(label),
                    size: wgpu::Extent3d {
                        width: config.width,
                        height: config.height,
                        depth_or_array_layers: 1,
                    },
                    mip_level_count: 1,
                    sample_count: samples,
                    dimension: wgpu::TextureDimension::D2,
                    format,
                    usage: wgpu::TextureUsages::RENDER_ATTACHMENT,
                    view_formats: &[],
                })
                .create_view(&Default::default())
        };
        Self {
            depth: attachment("CAD depth", DEPTH_FORMAT),
            multisample: (samples > 1).then(|| attachment("CAD multisample", config.format)),
        }
    }
}

pub struct Graphics {
    surface: wgpu::Surface<'static>,
    config: wgpu::SurfaceConfiguration,
    pub device: wgpu::Device,
    pub queue: wgpu::Queue,
    pub description: String,
    pub monitor: Option<Monitor>,
    pub cad: Renderer,
    overlay: egui_wgpu::Renderer,
    samples: u32,
    targets: Targets,
}

impl Graphics {
    pub async fn new(window: Arc<Window>) -> Result<Self> {
        let size = window.inner_size();
        let instance = wgpu::Instance::new(&wgpu::InstanceDescriptor::from_env_or_default());
        let surface = instance
            .create_surface(window)
            .map_err(|e| Error::unsupported(e.to_string()))?;
        let adapter = instance
            .request_adapter(&wgpu::RequestAdapterOptions {
                power_preference: wgpu::PowerPreference::HighPerformance,
                compatible_surface: Some(&surface),
                force_fallback_adapter: false,
            })
            .await
            .map_err(|e| Error::unsupported(e.to_string()))?;
        let info = adapter.get_info();
        let description = format!("{:?}  ·  {}", info.backend, info.name);
        let (device, queue) = adapter
            .request_device(&wgpu::DeviceDescriptor {
                label: Some("Gensolid native"),
                required_limits: wgpu::Limits::default().using_resolution(adapter.limits()),
                ..Default::default()
            })
            .await
            .map_err(|e| Error::unsupported(e.to_string()))?;
        let mut config = surface
            .get_default_config(&adapter, size.width.max(1), size.height.max(1))
            .ok_or_else(|| Error::unsupported("GPU cannot present to this window"))?;
        // Pace foreground redraws with the display, even when the scene is still.
        config.present_mode = wgpu::PresentMode::Fifo;
        if let Some(format) = surface
            .get_capabilities(&adapter)
            .formats
            .into_iter()
            .find(wgpu::TextureFormat::is_srgb)
        {
            config.format = format;
        }
        surface.configure(&device, &config);
        let samples = if [config.format, DEPTH_FORMAT].into_iter().all(|f| {
            adapter
                .get_texture_format_features(f)
                .flags
                .sample_count_supported(4)
        }) {
            4
        } else {
            1
        };
        eprintln!("wgpu {description} · {:?} · MSAA {samples}x", config.format);
        let targets = Targets::new(&device, &config, samples);
        let cad = Renderer::new(&device, config.format, samples);
        let overlay = egui_wgpu::Renderer::new(&device, config.format, None, 1, false);
        Ok(Self {
            surface,
            config,
            device,
            queue,
            description,
            monitor: Monitor::new(&info),
            cad,
            overlay,
            samples,
            targets,
        })
    }

    pub fn resize(&mut self, width: u32, height: u32) {
        if width == 0 || height == 0 || (width == self.config.width && height == self.config.height)
        {
            return;
        }
        self.config.width = width;
        self.config.height = height;
        self.surface.configure(&self.device, &self.config);
        self.targets = Targets::new(&self.device, &self.config, self.samples);
    }

    pub fn acquire(&mut self) -> Result<Option<wgpu::SurfaceTexture>> {
        match self.surface.get_current_texture() {
            Ok(frame) => Ok(Some(frame)),
            Err(wgpu::SurfaceError::Lost | wgpu::SurfaceError::Outdated) => {
                self.surface.configure(&self.device, &self.config);
                Ok(None)
            }
            Err(wgpu::SurfaceError::Timeout) => Ok(None),
            Err(wgpu::SurfaceError::OutOfMemory) => Err(Error::new(
                ErrorCode::CapacityExceeded,
                "GPU surface allocation failed",
            )),
            Err(e) => Err(Error::internal(e.to_string())),
        }
    }

    pub fn draw(
        &mut self,
        frame: wgpu::SurfaceTexture,
        context: &egui::Context,
        output: egui::FullOutput,
        viewport: Option<Viewport>,
    ) {
        let scale = output.pixels_per_point;
        let screen = egui_wgpu::ScreenDescriptor {
            size_in_pixels: [self.config.width, self.config.height],
            pixels_per_point: scale,
        };
        let view = frame.texture.create_view(&Default::default());
        let jobs = context.tessellate(output.shapes, scale);
        let mut encoder = self.device.create_command_encoder(&Default::default());
        for (id, delta) in &output.textures_delta.set {
            self.overlay
                .update_texture(&self.device, &self.queue, *id, delta);
        }
        let commands =
            self.overlay
                .update_buffers(&self.device, &self.queue, &mut encoder, &jobs, &screen);
        {
            let color = if self.config.format.is_srgb() {
                wgpu::Color {
                    r: 0.835,
                    g: 0.871,
                    b: 0.904,
                    a: 1.0,
                }
            } else {
                wgpu::Color {
                    r: 0.924,
                    g: 0.941,
                    b: 0.957,
                    a: 1.0,
                }
            };
            let multi = self.targets.multisample.as_ref();
            let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("CAD viewport"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: multi.unwrap_or(&view),
                    resolve_target: multi.map(|_| &view),
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(color),
                        store: if multi.is_some() {
                            wgpu::StoreOp::Discard
                        } else {
                            wgpu::StoreOp::Store
                        },
                    },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &self.targets.depth,
                    depth_ops: Some(wgpu::Operations {
                        load: wgpu::LoadOp::Clear(1.0),
                        store: wgpu::StoreOp::Discard,
                    }),
                    stencil_ops: None,
                }),
                ..Default::default()
            });
            if let Some(v) = viewport {
                let w = self.config.width as f32;
                let h = self.config.height as f32;
                let x = (v.rect.left() * scale).round().clamp(0.0, w);
                let y = (v.rect.top() * scale).round().clamp(0.0, h);
                let dx = (v.rect.right() * scale).round().min(w) - x;
                let dy = (v.rect.bottom() * scale).round().min(h) - y;
                if dx >= 1.0 && dy >= 1.0 {
                    pass.set_viewport(x, y, dx, dy, 0.0, 1.0);
                    pass.set_scissor_rect(x as u32, y as u32, dx as u32, dy as u32);
                    self.cad
                        .draw(&self.queue, &mut pass, v.clip, v.solid, v.edges);
                }
            }
        }
        {
            let pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("Viewer interface"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &view,
                    resolve_target: None,
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Load,
                        store: wgpu::StoreOp::Store,
                    },
                })],
                ..Default::default()
            });
            self.overlay
                .render(&mut pass.forget_lifetime(), &jobs, &screen);
        }
        self.queue
            .submit(commands.into_iter().chain([encoder.finish()]));
        for id in &output.textures_delta.free {
            self.overlay.free_texture(id);
        }
        frame.present();
    }
}
