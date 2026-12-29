use super::{
    document::Document,
    graphics::Graphics,
    metrics::{FrameRate, Metrics, Monitor},
    ui::Interface,
};
use gensolid_core::{Error, Result};
use std::{path::PathBuf, sync::Arc, time::Instant};
use winit::{
    application::ApplicationHandler,
    dpi::LogicalSize,
    event::WindowEvent,
    event_loop::{ActiveEventLoop, ControlFlow, EventLoopProxy},
    window::{Window, WindowId},
};

pub struct Loaded(Result<Box<Document>>);

pub struct Application {
    proxy: EventLoopProxy<Loaded>,
    initial: Option<PathBuf>,
    desktop: Option<Desktop>,
    error: Option<Error>,
}

struct Desktop {
    window: Arc<Window>,
    graphics: Graphics,
    input: egui_winit::State,
    ui: Interface,
    rate: FrameRate,
    occluded: bool,
    next_frame: Option<Instant>,
}

impl Desktop {
    fn new(events: &ActiveEventLoop) -> Result<Self> {
        let mut attrs = Window::default_attributes()
            .with_title("Gensolid  ·  STEP Viewer")
            .with_inner_size(LogicalSize::new(1200.0, 760.0))
            .with_min_inner_size(LogicalSize::new(780.0, 510.0));
        if let Some(monitor) = events.primary_monitor() {
            let size = monitor.size().to_logical::<f64>(monitor.scale_factor());
            attrs = attrs.with_inner_size(LogicalSize::new(
                (size.width * 0.9).min(1200.0),
                (size.height * 0.86).min(800.0),
            ));
        }
        let window = Arc::new(
            events
                .create_window(attrs)
                .map_err(|e| Error::internal(e.to_string()))?,
        );
        let graphics = pollster::block_on(Graphics::new(window.clone()))?;
        let context = egui::Context::default();
        let ui = Interface::new(&context, graphics.description.clone())?;
        let input = egui_winit::State::new(
            context,
            egui::ViewportId::ROOT,
            window.as_ref(),
            Some(window.scale_factor() as f32),
            None,
            Some(graphics.device.limits().max_texture_dimension_2d as usize),
        );
        Ok(Self {
            window,
            graphics,
            input,
            ui,
            rate: FrameRate::default(),
            occluded: false,
            next_frame: None,
        })
    }

    fn load(&mut self, path: Option<PathBuf>, proxy: EventLoopProxy<Loaded>) {
        if self.ui.loading {
            return;
        }
        self.ui.error = None;
        self.ui.loading = true;
        let spawn = std::thread::Builder::new()
            .name("step-import".into())
            .spawn(move || {
                let result = Document::load(path.as_deref()).map(Box::new);
                let _ = proxy.send_event(Loaded(result));
            });
        if let Err(e) = spawn {
            self.ui.loading = false;
            self.ui.error = Some(e.to_string());
        }
        self.window.request_redraw();
    }

    fn finish_load(&mut self, result: Result<Box<Document>>) {
        self.ui.loading = false;
        let gpu = &mut self.graphics;
        match result.and_then(|doc| {
            gpu.cad.set_scene(&gpu.device, &doc.data.scene)?;
            Ok(doc)
        }) {
            Ok(doc) => {
                self.window
                    .set_title(&format!("{}   —   Gensolid", doc.name));
                self.ui.set_document(doc);
            }
            Err(e) => {
                eprintln!("STEP import failed: {e}");
                self.ui.error = Some(e.to_string());
            }
        }
        self.window.request_redraw();
    }

    fn paint(&mut self) -> Result<()> {
        self.next_frame = None;
        let size = self.window.inner_size();
        if self.occluded || size.width == 0 || size.height == 0 {
            self.rate = FrameRate::default();
            return Ok(());
        }
        self.graphics.resize(size.width, size.height);
        let Some(frame) = self.graphics.acquire()? else {
            self.window.request_redraw();
            return Ok(());
        };
        let input = self.input.take_egui_input(&self.window);
        let ctx = self.input.egui_ctx().clone();
        let metrics = Metrics {
            memory: self.graphics.monitor.as_mut().and_then(Monitor::sample),
            fps: self.rate.fps,
            paused: !self.window.has_focus(),
        };
        let mut viewport = None;
        let mut output = ctx.run(input, |ctx| {
            viewport = self.ui.show(ctx, metrics);
            if !metrics.paused {
                ctx.request_repaint();
            } else {
                ctx.request_repaint_after(std::time::Duration::from_secs(1));
            }
        });
        self.input
            .handle_platform_output(&self.window, std::mem::take(&mut output.platform_output));
        if self.ui.instances_dirty
            && let Some(doc) = &self.ui.document
        {
            self.graphics.cad.update_instances(
                &self.graphics.queue,
                &doc.data.scene,
                doc.selected,
                &doc.hidden,
            );
            self.ui.instances_dirty = false;
        }
        if let Some(change) = output.viewport_output.get(&egui::ViewportId::ROOT) {
            self.next_frame = Instant::now().checked_add(change.repaint_delay);
        }
        self.graphics.draw(frame, &ctx, output, viewport);
        if !metrics.paused {
            self.rate.presented(Instant::now());
        }
        Ok(())
    }
}

impl Application {
    pub fn new(proxy: EventLoopProxy<Loaded>, initial: Option<PathBuf>) -> Self {
        Self {
            proxy,
            initial,
            desktop: None,
            error: None,
        }
    }

    pub fn finish(self) -> Result<()> {
        self.error.map_or(Ok(()), Err)
    }
}

impl ApplicationHandler<Loaded> for Application {
    fn resumed(&mut self, events: &ActiveEventLoop) {
        if self.desktop.is_some() {
            return;
        }
        match Desktop::new(events) {
            Ok(mut desktop) => {
                desktop.load(self.initial.take(), self.proxy.clone());
                self.desktop = Some(desktop);
            }
            Err(error) => {
                self.error = Some(error);
                events.exit();
            }
        }
    }

    fn user_event(&mut self, _: &ActiveEventLoop, loaded: Loaded) {
        if let Some(d) = self.desktop.as_mut() {
            d.finish_load(loaded.0);
        }
    }

    fn window_event(&mut self, events: &ActiveEventLoop, id: WindowId, event: WindowEvent) {
        let Some(d) = self.desktop.as_mut() else {
            return;
        };
        if id != d.window.id() {
            return;
        }
        let response = d.input.on_window_event(&d.window, &event);
        match event {
            WindowEvent::CloseRequested => events.exit(),
            WindowEvent::DroppedFile(path) => d.load(Some(path), self.proxy.clone()),
            WindowEvent::RedrawRequested => {
                if let Err(error) = d.paint() {
                    self.error = Some(error);
                    events.exit();
                    return;
                }
                if std::mem::take(&mut d.ui.open_requested) {
                    #[cfg(any(target_os = "windows", target_os = "macos"))]
                    if let Some(path) = rfd::FileDialog::new()
                        .set_parent(d.window.as_ref())
                        .add_filter("STEP", &["step", "stp", "STEP", "STP"])
                        .pick_file()
                    {
                        d.load(Some(path), self.proxy.clone());
                    }
                }
            }
            WindowEvent::Occluded(hidden) => {
                d.occluded = hidden;
                d.rate = FrameRate::default();
                if !hidden {
                    d.window.request_redraw();
                }
            }
            WindowEvent::Focused(_) => {
                d.rate = FrameRate::default();
                d.window.request_redraw();
            }
            WindowEvent::Resized(_) => d.window.request_redraw(),
            _ if response.repaint => d.window.request_redraw(),
            _ => {}
        }
    }

    fn about_to_wait(&mut self, events: &ActiveEventLoop) {
        if let Some(d) = self.desktop.as_mut()
            && let Some(when) = d.next_frame
        {
            if when > Instant::now() {
                events.set_control_flow(ControlFlow::WaitUntil(when));
                return;
            }
            d.next_frame = None;
            d.window.request_redraw();
        }
        events.set_control_flow(ControlFlow::Wait);
    }
}
