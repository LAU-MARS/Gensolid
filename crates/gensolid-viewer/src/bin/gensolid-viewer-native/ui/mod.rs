//! Desktop controls. The center panel is transparent over the wgpu viewport.
mod tree;

use super::{document::Document, metrics::Metrics};
use egui::{
    Align, Align2, Button, Color32, Context, FontId, Frame, Key, Layout, Margin, PointerButton,
    Pos2, Rect, RichText, Sense, Stroke, Ui, Vec2, vec2,
};
use gensolid_core::{Error, Result};
use gensolid_viewer::scene::{
    camera::{Camera, View},
    selection,
};

const INK: Color32 = Color32::from_rgb(26, 45, 63);
const MUTED: Color32 = Color32::from_rgb(83, 105, 125);
const TEAL: Color32 = Color32::from_rgb(3, 111, 111);
const GRID: Color32 = Color32::from_rgb(209, 220, 228);
const LIGHT: Color32 = Color32::from_rgb(242, 246, 249);

pub struct Viewport {
    pub rect: Rect,
    pub clip: [[f32; 4]; 4],
    pub solid: bool,
    pub edges: bool,
}

#[derive(PartialEq, Clone, Copy, Default)]
enum Style {
    #[default]
    Edged,
    Solid,
    Wire,
}

#[derive(Default)]
pub struct Interface {
    pub document: Option<Box<Document>>,
    pub loading: bool,
    pub error: Option<String>,
    pub instances_dirty: bool,
    pub open_requested: bool,
    gpu: String,
    style: Style,
    chinese: bool,
}

// Use installed fonts. No font files are redistributed with the viewer.
fn fonts(ctx: &Context) -> Result<bool> {
    use egui::{FontData, FontDefinitions, FontFamily};
    let mut fonts = FontDefinitions::empty();
    let windows = std::env::var_os("WINDIR").map(std::path::PathBuf::from);
    let read = |name: &str, paths: &[&str]| {
        windows
            .as_ref()
            .and_then(|p| std::fs::read(p.join("Fonts").join(name)).ok())
            .or_else(|| paths.iter().find_map(|p| std::fs::read(p).ok()))
    };
    let latin = read(
        "segoeui.ttf",
        &[
            "/System/Library/Fonts/Supplemental/Arial.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "/usr/share/fonts/dejavu-sans-fonts/DejaVuSans.ttf",
            "/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf",
        ],
    );
    let cjk = read(
        "msyh.ttc",
        &[
            "/System/Library/Fonts/PingFang.ttc",
            "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        ],
    );
    let chinese = cjk.is_some();
    for (name, data) in [("system", latin), ("system-cjk", cjk)] {
        if let Some(bytes) = data {
            fonts
                .font_data
                .insert(name.into(), FontData::from_owned(bytes).into());
            for family in [FontFamily::Proportional, FontFamily::Monospace] {
                fonts.families.entry(family).or_default().push(name.into());
            }
        }
    }
    if fonts.font_data.is_empty() {
        return Err(Error::unsupported("No supported system font found"));
    }
    ctx.set_fonts(fonts);
    Ok(chinese)
}

fn cube(ui: &Ui, center: Pos2, radius: f32, color: Color32) {
    let p = ui.painter();
    let r = radius;
    let points = [
        vec2(0.0, -r),
        vec2(r * 0.87, -r * 0.5),
        vec2(r * 0.87, r * 0.5),
        vec2(0.0, r),
        vec2(-r * 0.87, r * 0.5),
        vec2(-r * 0.87, -r * 0.5),
    ];
    let stroke = Stroke::new((r / 8.0).max(1.25), color);
    for (i, q) in points.iter().enumerate() {
        p.line_segment([center + *q, center + points[(i + 1) % 6]], stroke);
    }
    for i in [1, 3, 5] {
        p.line_segment([center, center + points[i]], stroke);
    }
}

impl Interface {
    pub fn new(ctx: &Context, gpu: String) -> Result<Self> {
        let chinese = fonts(ctx)?;
        ctx.set_visuals(egui::Visuals::light());
        ctx.style_mut(|s| {
            s.visuals.selection.bg_fill = Color32::from_rgb(209, 239, 237);
            s.visuals.selection.stroke = Stroke::new(1.0_f32, TEAL);
            s.visuals.widgets.inactive.weak_bg_fill = LIGHT;
            s.visuals.widgets.inactive.fg_stroke.color = INK;
            s.visuals.widgets.hovered.weak_bg_fill = Color32::from_rgb(218, 232, 239);
            s.visuals.panel_fill = Color32::WHITE;
            s.visuals.widgets.noninteractive.bg_stroke.color = GRID;
            s.spacing.button_padding = vec2(11.0, 6.0);
            s.spacing.interact_size.y = 27.0;
        });
        Ok(Self {
            gpu,
            chinese,
            ..Self::default()
        })
    }

    pub fn set_document(&mut self, doc: Box<Document>) {
        self.document = Some(doc);
        self.instances_dirty = true;
        self.error = None;
        self.style = Style::Edged;
    }

    pub fn show(&mut self, ctx: &Context, metrics: Metrics) -> Option<Viewport> {
        let zh = self.chinese;
        let tr = |cn, en| if zh { cn } else { en };
        let input = |key| ctx.input(|i| i.key_pressed(key));
        egui::TopBottomPanel::top("title")
            .exact_height(50.0)
            .frame(Frame::NONE.fill(INK).inner_margin(Margin::symmetric(16, 0)))
            .show(ctx, |ui| {
                ui.horizontal_centered(|ui| {
                    let (rect, _) = ui.allocate_exact_size(vec2(25.0, 26.0), Sense::hover());
                    cube(ui, rect.center(), 12.0, Color32::from_rgb(80, 215, 193));
                    ui.label(
                        RichText::new("Gensolid")
                            .size(19.0)
                            .strong()
                            .color(Color32::WHITE),
                    );
                    ui.add_space(8.0);
                    ui.colored_label(Color32::from_rgb(109, 141, 160), "/");
                    ui.add_space(6.0);
                    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                        #[cfg(any(target_os = "windows", target_os = "macos"))]
                        {
                            let open = Button::new(
                                RichText::new(tr("打开 STEP", "Open STEP")).color(Color32::WHITE),
                            )
                            .fill(TEAL)
                            .corner_radius(5);
                            if ui
                                .add_enabled(!self.loading, open)
                                .on_hover_text("Ctrl + O")
                                .clicked()
                                || (!self.loading
                                    && input(Key::O)
                                    && ctx.input(|i| i.modifiers.command))
                            {
                                self.open_requested = true;
                            }
                        }
                        ui.with_layout(Layout::left_to_right(Align::Center), |ui| {
                            if self.loading {
                                ui.spinner();
                                ui.label(
                                    RichText::new(tr(
                                        "读取装配与生成网格…",
                                        "Reading and tessellating…",
                                    ))
                                    .color(LIGHT),
                                );
                            } else if let Some(doc) = &self.document {
                                ui.add(
                                    egui::Label::new(
                                        RichText::new(&doc.name).size(14.0).color(LIGHT),
                                    )
                                    .truncate(),
                                );
                            }
                        });
                    });
                })
            });
        if let Some(error) = self.error.clone() {
            egui::TopBottomPanel::top("error")
                .frame(
                    Frame::NONE
                        .fill(Color32::from_rgb(255, 239, 229))
                        .inner_margin(10),
                )
                .show(ctx, |ui| {
                    ui.horizontal_top(|ui| {
                        if ui.button(tr("关闭", "Dismiss")).clicked() {
                            self.error = None
                        }
                        ui.colored_label(Color32::from_rgb(144, 61, 22), error);
                    })
                });
        }
        egui::TopBottomPanel::bottom("status").exact_height(30.0)
            .frame(Frame::NONE.fill(Color32::WHITE).inner_margin(Margin::symmetric(14,0)))
            .show(ctx,|ui|ui.horizontal_centered(|ui|{
                ui.colored_label(TEAL,"wgpu");
                ui.label(RichText::new(&self.gpu).size(12.0).color(MUTED));
                ui.with_layout(Layout::right_to_left(Align::Center),|ui|{
                    if let Some(doc)=&self.document {
                        let scene=&doc.data.scene;
                        let status=if zh {format!("{} 个原型    ·    {} / {} 个实例可见    ·    {} 个三角形    ·    {:.2} s",
                            scene.prototypes.len(),scene.occurrences.len()-doc.hidden.len(),
                            scene.occurrences.len(),doc.triangles,doc.elapsed)}
                        else {format!("{} prototypes   ·   {}/{} visible   ·   {} triangles   ·   {:.2} s",
                            scene.prototypes.len(),scene.occurrences.len()-doc.hidden.len(),
                            scene.occurrences.len(),doc.triangles,doc.elapsed)};
                        ui.add(egui::Label::new(RichText::new(status).size(12.0).color(MUTED)).truncate());
                    }
                });
            }));
        let Some(doc) = self.document.as_mut() else {
            egui::CentralPanel::default()
                .frame(Frame::NONE)
                .show(ctx, |ui| {
                    performance(ui, metrics, zh);
                    ui.centered_and_justified(|ui| {
                        ui.heading(if self.loading {
                            tr("正在打开 STEP…", "Opening STEP…")
                        } else {
                            tr("拖入 STEP 文件", "Drop a STEP file here")
                        })
                    });
                });
            return None;
        };
        self.instances_dirty |= tree::show(ctx, doc, zh);
        if input(Key::F) {
            doc.camera.fit();
        }
        if input(Key::Escape) && doc.selected.take().is_some() {
            self.instances_dirty = true;
        }
        if input(Key::H)
            && let Some(id) = doc.selected
        {
            doc.hidden.insert(id);
            self.instances_dirty = true;
        }
        egui::TopBottomPanel::top("views")
            .exact_height(46.0)
            .frame(
                Frame::NONE
                    .fill(Color32::WHITE)
                    .inner_margin(Margin::symmetric(12, 0)),
            )
            .show(ctx, |ui| {
                ui.horizontal_centered(|ui| {
                    ui.spacing_mut().item_spacing.x = 4.0;
                    for (text, view) in [
                        (tr("等轴测", "Iso"), View::Iso),
                        (tr("正视", "Front"), View::Front),
                        (tr("俯视", "Top"), View::Top),
                        (tr("右视", "Right"), View::Right),
                    ] {
                        if ui.button(text).clicked() {
                            doc.camera.preset(view);
                        }
                    }
                    if ui
                        .button(tr("适合窗口", "Fit"))
                        .on_hover_text("F")
                        .clicked()
                    {
                        doc.camera.fit();
                    }
                    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                        let any_edges = doc
                            .data
                            .scene
                            .prototypes
                            .iter()
                            .any(|p| !p.mesh.edges.is_empty());
                        for (text, mode) in [
                            (tr("线框", "Wire"), Style::Wire),
                            (tr("着色", "Solid"), Style::Solid),
                            (tr("着色带边", "Edges"), Style::Edged),
                        ] {
                            let button = Button::selectable(self.style == mode, text);
                            if ui
                                .add_enabled(mode != Style::Wire || any_edges, button)
                                .clicked()
                            {
                                self.style = mode;
                            }
                        }
                    });
                })
            });
        let rect = egui::CentralPanel::default()
            .frame(Frame::NONE)
            .show(ctx, |ui| {
                let rect = ui.max_rect();
                let drag = ui.allocate_rect(rect, Sense::click_and_drag());
                let delta = drag.drag_delta();
                if drag.dragged_by(PointerButton::Secondary)
                    || drag.dragged_by(PointerButton::Middle)
                    || (drag.dragged() && ctx.input(|i| i.modifiers.shift))
                {
                    doc.camera.pan(delta.x.into(), delta.y.into());
                } else if drag.dragged_by(PointerButton::Primary) {
                    doc.camera.orbit(delta.x.into(), delta.y.into());
                }
                if drag.double_clicked() {
                    doc.camera.fit();
                } else if drag.clicked()
                    && let Some(at) = drag.interact_pointer_pos()
                {
                    let q = (at - rect.center()) / rect.size();
                    let m = doc
                        .camera
                        .clip_from_scene(rect.width().into(), rect.height().into());
                    doc.selected = selection::pick(
                        &doc.data.scene,
                        &doc.hidden,
                        m,
                        [(q.x * 2.0).into(), (-q.y * 2.0).into()],
                    );
                    self.instances_dirty = true;
                    ctx.request_repaint();
                }
                if let Some(pos) = drag.hover_pos() {
                    let scroll = ui.input(|i| i.smooth_scroll_delta.y);
                    let anchor = pos - rect.center();
                    doc.camera.zoom_at(
                        (f64::from(scroll) * 0.004).exp(),
                        [anchor.x.into(), anchor.y.into()],
                    );
                }
                axes(ui, rect.left_bottom() + vec2(60.0, -62.0), &doc.camera);
                performance(ui, metrics, zh);
                ui.painter().text(
                    rect.right_bottom() - vec2(18.0, 15.0),
                    Align2::RIGHT_BOTTOM,
                    tr(
                        "左键旋转   ·   右键平移   ·   滚轮缩放   ·   双击适合窗口",
                        "Orbit: drag    Pan: right drag    Zoom: wheel    Fit: double click",
                    ),
                    FontId::proportional(12.0),
                    MUTED,
                );
                rect
            })
            .inner;
        Some(Viewport {
            rect,
            clip: doc
                .camera
                .clip_from_scene(rect.width().into(), rect.height().into()),
            solid: self.style != Style::Wire,
            edges: self.style != Style::Solid,
        })
    }
}

// Paint directly on the viewport so the readout never captures camera input.
fn performance(ui: &Ui, metrics: Metrics, zh: bool) {
    let painter = ui.painter();
    let top_right = ui.max_rect().right_top() + vec2(-16.0, 14.0);
    let rect = Rect::from_min_size(top_right - vec2(286.0, 0.0), vec2(286.0, 40.0));
    painter.rect(
        rect,
        6,
        Color32::from_white_alpha(238),
        Stroke::new(1.0_f32, GRID),
        egui::StrokeKind::Inside,
    );
    let at = |x: f32, y: f32| rect.min + vec2(x, y);
    let fps = match (metrics.paused, metrics.fps) {
        (true, _) => if zh { "暂停" } else { "Idle" }.to_owned(),
        (_, Some(value)) => format!("{value:.1}"),
        _ => "–".to_owned(),
    };
    painter.text(
        at(57.0, 20.0),
        Align2::RIGHT_CENTER,
        fps,
        FontId::proportional(17.0),
        TEAL,
    );
    painter.text(
        at(63.0, 21.0),
        Align2::LEFT_CENTER,
        "FPS",
        FontId::proportional(12.0),
        MUTED,
    );
    painter.line_segment([at(96.0, 9.0), at(96.0, 31.0)], Stroke::new(1.0_f32, GRID));
    let name = if zh { "整卡显存" } else { "VRAM" };
    let (value, y) = if let Some(m) = metrics.memory {
        let bar = Rect::from_min_max(at(109.0, 28.0), at(273.0, 31.0));
        painter.rect_filled(bar, 2, GRID);
        let ratio = m.used as f32 / m.total as f32;
        let fill = Rect::from_min_size(bar.min, vec2(bar.width() * ratio, bar.height()));
        painter.rect_filled(fill, 2, TEAL);
        (format!("{} / {} MiB", m.used >> 20, m.total >> 20), 15.0)
    } else {
        (if zh { "不可用" } else { "Unavailable" }.to_owned(), 20.0)
    };
    painter.text(
        at(109.0, y),
        Align2::LEFT_CENTER,
        name,
        FontId::proportional(12.0),
        MUTED,
    );
    painter.text(
        at(273.0, y),
        Align2::RIGHT_CENTER,
        value,
        FontId::proportional(13.0),
        INK,
    );
}

fn axes(ui: &Ui, center: Pos2, camera: &Camera) {
    let [right, up, _] = camera.axes();
    let painter = ui.painter();
    for (x, y, name, color) in [
        (right.x, up.x, "X", Color32::from_rgb(183, 58, 48)),
        (right.y, up.y, "Y", Color32::from_rgb(36, 128, 89)),
        (right.z, up.z, "Z", Color32::from_rgb(39, 101, 179)),
    ] {
        let direction = Vec2::new(x as f32, -y as f32);
        painter.line_segment(
            [center, center + direction * 32.0],
            Stroke::new(2.0_f32, color),
        );
        painter.text(
            center + direction * 43.0,
            Align2::CENTER_CENTER,
            name,
            FontId::proportional(13.0),
            color,
        );
    }
    painter.circle_filled(center, 3.0, INK);
}
