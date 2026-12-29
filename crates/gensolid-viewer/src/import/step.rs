//! STEP document transfer and output-only tessellation in millimetres.

use crate::scene::{Mesh, Occurrence, Prototype, Scene};
use gensolid_core::{Error, ErrorCode, Result, Tolerance};
use gensolid_geom::{Curve, Surface};
use gensolid_math::Aabb;
use gensolid_mesh::body_tessellate_with_edges;
use gensolid_step::{LengthUnit, StepDocument, StepOccurrence, StepOptions, StepReader};
use gensolid_topo::{BodyId, BodyKind};
use std::collections::HashMap;

/// Retain the source document so topology handles always refer to their owner.
pub struct LoadedStep {
    /// Local prototype meshes and world placements.
    pub scene: Scene,
    /// Checked bodies keyed by the same item IDs as the scene prototypes.
    pub document: StepDocument,
}

/// Read the complete assembly, failing atomically if any item cannot be displayed.
/// The reader normalizes both positions and placement origins to millimetres.
/// Coordinates with no declared length unit are interpreted as millimetres.
pub fn read(text: &str) -> Result<LoadedStep> {
    let options = StepOptions {
        unit: LengthUnit::Millimetre,
        ..StepOptions::default()
    };
    let document = StepReader::new(text, options)?.transfer(&[])?;
    let mut prototypes = Vec::with_capacity(document.bodies.len());
    let mut by_item = HashMap::with_capacity(document.bodies.len());
    for (&item, &body) in &document.bodies {
        let mesh = tessellate(&document, body)
            .map_err(|e| Error::new(e.code(), format!("STEP item #{item}: {}", e.message())))?;
        by_item.insert(item, prototypes.len());
        prototypes.push(Prototype {
            item,
            mesh,
            color: None,
        });
    }
    // Only styles attached directly to a transferred item describe the whole
    // prototype. A face's colour must never leak onto the rest of its body.
    for style in &document.metadata.colors {
        if let Some(&index) = by_item.get(&style.target) {
            prototypes[index].color.get_or_insert(style.rgb);
        }
    }

    let mut occurrences = Vec::with_capacity(document.assembly.occurrences.len());
    for placement in &document.assembly.occurrences {
        let &prototype = by_item.get(&placement.item).ok_or_else(|| {
            Error::internal(format!("missing STEP prototype #{}", placement.item))
        })?;
        occurrences.push(Occurrence {
            prototype,
            transform: placement.transform,
            name: label(&document, placement),
            root: placement.root,
            path: placement.path.clone(),
        });
    }
    Ok(LoadedStep {
        scene: Scene::new(prototypes, occurrences)?,
        document,
    })
}

fn label(doc: &StepDocument, placement: &StepOccurrence) -> String {
    [
        placement.path.last().copied(),
        placement.product,
        Some(placement.item),
        placement.representation,
    ]
    .into_iter()
    .flatten()
    .find_map(|id| doc.metadata.names.get(&id))
    .cloned()
    .unwrap_or_else(|| format!("#{}", placement.item))
}

fn tessellate(doc: &StepDocument, body: BodyId) -> Result<Mesh> {
    let kind = doc.model.body(body)?.kind;
    if !matches!(kind, BodyKind::Solid | BodyKind::Sheet) {
        return Err(Error::unimplemented(format!(
            "STEP display does not support {kind:?} bodies"
        )));
    }
    let chord = display_chord(doc, body)?;
    let (mesh, edges) = body_tessellate_with_edges(&doc.model, body, chord)?;
    Mesh::new(mesh.vertices, indices(mesh.triangles)?, indices(edges)?)
}

fn indices<const N: usize>(source: Vec<[usize; N]>) -> Result<Vec<[u32; N]>> {
    source
        .into_iter()
        .map(|primitive| {
            let mut out = [0; N];
            for (dst, index) in out.iter_mut().zip(primitive) {
                *dst = u32::try_from(index).map_err(|_| {
                    Error::new(ErrorCode::CapacityExceeded, "STEP display index overflow")
                })?;
            }
            Ok(out)
        })
        .collect()
}

// Estimate a prototype's scale solely for choosing display resolution.
// The camera uses the actual mesh positions. A closed circle may have only
// one vertex, and a complete sphere or torus may have no edges at all.
fn display_chord(doc: &StepDocument, body: BodyId) -> Result<Tolerance> {
    let model = &doc.model;
    let mut points = model
        .body_vertices(body)?
        .into_iter()
        .map(|id| model.vertex(id).map(|v| v.point))
        .collect::<Result<Vec<_>>>()?;
    for id in model.body_edges(body)? {
        let curve = model
            .edge(id)?
            .curve
            .ok_or_else(|| Error::unsupported("missing edge curve"))?;
        if !matches!(model.geom().curve(curve)?, Curve::Line(_)) {
            let range = doc.edge_range(id)?;
            for i in 0..4 {
                let t = range.lo + (range.hi - range.lo) * f64::from(i) / 4.0;
                points.push(model.geom().eval_curve(curve, t)?.point);
            }
        }
    }
    let mut size = Aabb::from_points(points).map_or(0.0, |b| b.diagonal().length());
    for id in model.body_faces(body)? {
        let face = model.face(id)?;
        if face.loops.is_empty()
            && let Some(surface) = face.surface
        {
            let diameter = match model.geom().surface(surface)? {
                Surface::Sphere(s) => 2.0 * s.radius(),
                Surface::Torus(t) => 2.0 * (t.radii().0 + t.radii().1),
                Surface::BSurface(s) => Aabb::from_points(s.points().iter().copied())
                    .map_or(0.0, |b| b.diagonal().length()),
                _ => 0.0,
            };
            size = size.max(diameter);
        }
    }
    let p = model.precision();
    Tolerance::new((size / 512.0).max(p.linear() * 64.0), p)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_face_style_is_not_a_prototype_style() -> Result<()> {
        let block = include_str!("../../../gensolid-step/tests/fixtures/block.step");
        let styled = block.replacen(
            "DATA;",
            "DATA;
            #500=COLOUR_RGB('',0.25,0.5,0.75);
            #501=FILL_AREA_STYLE_COLOUR('',#500);
            #502=FILL_AREA_STYLE('',(#501));
            #503=SURFACE_STYLE_FILL_AREA(#502);
            #504=SURFACE_SIDE_STYLE('',(#503));
            #505=SURFACE_STYLE_USAGE(.BOTH.,#504);
            #506=PRESENTATION_STYLE_ASSIGNMENT((#505));
            #507=STYLED_ITEM('',(#506),#17);",
            1,
        );
        let face = read(&styled)?;
        assert_eq!(face.document.metadata.colors.len(), 1);
        assert_eq!(face.document.metadata.colors[0].target, 17);
        assert_eq!(face.scene.prototypes[0].color, None);
        let body = read(&styled.replace("(#506),#17", "(#506),#15"))?;
        assert_eq!(body.scene.prototypes[0].color, Some([0.25, 0.5, 0.75]));
        Ok(())
    }
}
