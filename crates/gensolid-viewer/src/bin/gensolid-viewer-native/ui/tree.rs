//! Draw visible rows only; the index used for selection always refers to a placement.
use super::{Document, GRID, INK, LIGHT, MUTED, TEAL, cube};
use crate::document::Row;
use egui::{Align, Color32, Context, Frame, Layout, Margin, RichText, ScrollArea, Stroke, vec2};

pub(super) fn show(ctx: &Context, doc: &mut Document, zh: bool) -> bool {
    let mut changed = false;
    let tr = |cn, en| if zh { cn } else { en };
    let scene = &doc.data.scene;
    egui::SidePanel::left("assembly")
        .default_width(245.0)
        .width_range(205.0..=350.0)
        .frame(
            Frame::NONE
                .fill(Color32::WHITE)
                .inner_margin(Margin::symmetric(12, 10)),
        )
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label(
                    RichText::new(tr("装配结构", "Assembly"))
                        .size(16.0)
                        .strong()
                        .color(INK),
                );
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    if ui
                        .add_enabled(
                            !doc.hidden.is_empty(),
                            egui::Button::new(tr("全部显示", "Show all")),
                        )
                        .clicked()
                    {
                        doc.hidden.clear();
                        changed = true;
                    }
                });
            });
            ui.add_space(5.0);
            ui.separator();
            let available = (ui.available_height() - 156.0).max(80.0);
            ScrollArea::vertical()
                .auto_shrink([false, false])
                .max_height(available)
                .id_salt(&doc.name)
                .show_rows(ui, 25.0, doc.tree.len(), |ui, range| {
                    for row in &doc.tree[range] {
                        ui.horizontal(|ui| {
                            ui.spacing_mut().interact_size.y = 25.0;
                            ui.spacing_mut().item_spacing.x = 5.0;
                            match row {
                                Row::Group { name, depth } => {
                                    ui.add_space(11.0 * (*depth).min(5) as f32);
                                    let (r, _) = ui.allocate_exact_size(
                                        vec2(17.0, 18.0),
                                        egui::Sense::hover(),
                                    );
                                    cube(ui, r.center(), 8.0, TEAL);
                                    ui.add(
                                        egui::Label::new(RichText::new(name).strong().color(INK))
                                            .truncate(),
                                    )
                                    .on_hover_text(name);
                                }
                                Row::Item { index, depth } => {
                                    let id = *index;
                                    let occ = &scene.occurrences[id];
                                    ui.add_space(11.0 * (*depth).min(5) as f32);
                                    let mut visible = !doc.hidden.contains(&id);
                                    if ui
                                        .checkbox(&mut visible, "")
                                        .on_hover_text(tr("显示实例", "Visible"))
                                        .changed()
                                    {
                                        if visible {
                                            doc.hidden.remove(&id);
                                        } else {
                                            doc.hidden.insert(id);
                                        }
                                        changed = true;
                                    }
                                    let label = RichText::new(&occ.name).color(if visible {
                                        INK
                                    } else {
                                        MUTED
                                    });
                                    let selected = doc.selected == Some(id);
                                    if ui
                                        .add(egui::Button::selectable(selected, label).truncate())
                                        .on_hover_text(format!(
                                            "{}  ·  #{}  ·  {:?}",
                                            occ.name,
                                            scene.prototypes[occ.prototype].item,
                                            occ.path
                                        ))
                                        .clicked()
                                    {
                                        doc.selected = (!selected).then_some(id);
                                        changed = true;
                                    }
                                }
                            }
                        });
                    }
                });
            ui.separator();
            if let Some(id) = doc.selected {
                let occ = &scene.occurrences[id];
                ui.add(egui::Label::new(RichText::new(&occ.name).color(TEAL).strong()).truncate());
                let p = occ.transform.origin();
                ui.label(
                    RichText::new(format!(
                        "STEP #{}   ·   ID {}",
                        scene.prototypes[occ.prototype].item,
                        id + 1
                    ))
                    .color(MUTED),
                );
                ui.label(
                    RichText::new(format!("XYZ   {:.2}   {:.2}   {:.2}", p.x, p.y, p.z)).size(12.0),
                );
                ui.horizontal(|ui| {
                    if ui.button(tr("隔离", "Isolate")).clicked() {
                        doc.hidden = (0..scene.occurrences.len()).filter(|&i| i != id).collect();
                        changed = true;
                    }
                    if ui.button(tr("取消选择", "Deselect")).clicked() {
                        doc.selected = None;
                        changed = true;
                    }
                });
            } else {
                let d = scene.bounds.diagonal();
                ui.add_space(7.0);
                ui.label(
                    RichText::new(tr("包围盒尺寸  /  mm", "Bounds  /  mm"))
                        .size(12.0)
                        .color(MUTED),
                );
                ui.label(
                    RichText::new(format!("{:.2} × {:.2} × {:.2}", d.x, d.y, d.z))
                        .size(14.0)
                        .color(INK),
                );
                ui.add_space(6.0);
                Frame::NONE
                    .fill(LIGHT)
                    .corner_radius(5)
                    .inner_margin(8)
                    .stroke(Stroke::new(1.0_f32, GRID))
                    .show(ui, |ui| {
                        ui.label(
                            RichText::new(tr("拖入 STEP 文件以打开", "Drop STEP files here"))
                                .color(MUTED)
                                .size(12.0),
                        )
                    });
            }
        });
    changed
}
