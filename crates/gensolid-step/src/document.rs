//! Indexed source document and atomic checked transfer into a fresh model.
use super::*;
use gensolid_core::{ErrorCode, Tolerance};
use gensolid_geom::ParamRange;
use gensolid_topo::{EdgeId, FaceId, FinId, LoopId, VertexId};
use std::collections::{BTreeMap, BTreeSet};

/// Import controls. Precision and the optional repair cap are in target units.
#[derive(Clone, Copy, Debug, Default)]
pub struct StepOptions {
    /// Model precision.
    pub precision: Precision,
    /// Output unit. Preserve a common source unit by default, use mm for mixed units.
    pub unit: LengthUnit,
    /// Apply STEP length uncertainty to imported edges and vertices.
    /// Disabled by default so the file cannot silently relax a strict import.
    pub use_file_tolerance: bool,
    /// Enable loop ordering, exact PCurve reconstruction and bounded vertex
    /// tolerance repairs. None means the source is accepted or rejected as-is.
    pub healing: Option<Tolerance>,
}

/// A change made during explicitly enabled healing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StepRepair {
    /// Reordered a uniquely connected set of existing oriented edges.
    Reordered(LoopId),
    /// Reconstructed missing parameter-space geometry.
    RebuiltPCurve(FinId),
    /// Vertex, previous and new tolerance. The position is unchanged.
    VertexTolerance(VertexId, f64, f64),
}

/// Full periodic faces have no material boundary in Gensolid. Retain the
/// source vertex loop separately rather than inventing a zero-length edge.
#[derive(Clone, Debug, PartialEq)]
pub struct StepVertexLoop {
    /// VERTEX_LOOP in the input.
    pub source: u32,
    /// VERTEX_POINT in the input.
    pub vertex: u32,
    /// The associated kernel face.
    pub face: FaceId,
    /// Point in model coordinates.
    pub point: Point3,
    /// FACE_BOUND orientation.
    pub orientation: bool,
}

/// Checked shapes in local coordinates, indexed once per prototype. Apply
/// the corresponding occurrence transforms when evaluating an assembly.
pub struct StepDocument {
    /// Bodies of the transferred prototypes, with no duplicated instances.
    pub model: Model,
    /// Products, relationships and selected placements.
    pub assembly: StepAssembly,
    /// Styles and engineering attributes for the source document.
    pub metadata: StepMetadata,
    /// Source representation context IDs and conversions.
    pub contexts: BTreeMap<u32, StepUnits>,
    /// Item ID to checked local body. Multiple occurrences can share a body.
    pub bodies: BTreeMap<u32, BodyId>,
    /// STEP entity to all corresponding topology handles in this model.
    pub sources: BTreeMap<u32, Vec<EntityRef>>,
    /// Degenerate boundaries retained independently of the kernel's loops.
    pub vertex_loops: Vec<StepVertexLoop>,
    /// Ordered changes made to transferred shapes.
    pub repairs: Vec<StepRepair>,
}

impl StepDocument {
    /// Parameter bounds on the imported 3D carrier in increasing order.
    /// Available even for wire edges and shapes without STEP PCURVEs.
    /// A fin's sense determines whether it traverses this interval in reverse.
    pub fn edge_range(&self, edge: EdgeId) -> Result<ParamRange> {
        pcurve::edge_range(&self.model, edge)
    }
}

#[derive(Default)]
pub(crate) struct Transfer {
    pub extended: bool,
    pub heal: bool,
    pub sources: BTreeMap<u32, Vec<EntityRef>>,
    pub vertex_loops: Vec<StepVertexLoop>,
    pub repairs: Vec<StepRepair>,
    pub attachments: Vec<(FinId, u32, u32)>,
}
impl Transfer {
    pub fn map(&mut self, id: u32, r: EntityRef) {
        if self.extended {
            let handles = self.sources.entry(id).or_default();
            if !handles.contains(&r) {
                handles.push(r);
            }
        }
    }
    pub fn vertices(&mut self, ids: HashMap<u32, VertexId>) {
        for (k, v) in ids {
            self.map(k, EntityRef::Vertex(v));
        }
    }
}

/// Parse once, inspect roots and transfer all or a selection. No external file
/// access is performed. Source IDs remain stable across selections.
pub struct StepReader {
    data: HashMap<u32, Instance>,
    units: units::UnitIndex,
    options: StepOptions,
    assembly: StepAssembly,
    metadata: StepMetadata,
}
impl StepReader {
    /// Parse and index a Part 21 file, including its representation contexts.
    pub fn new(text: &str, options: StepOptions) -> Result<Self> {
        let mut data = parse_document(text)?;
        let metadata = metadata::extract(&data);
        let units = units::normalize(&mut data, options.unit)?;
        let assembly = assembly::index(&data, options.precision)?;
        Ok(Self {
            data,
            units,
            options,
            assembly,
            metadata,
        })
    }
    /// Assembly and selectable root IDs, before any body is transferred.
    pub fn assembly(&self) -> &StepAssembly {
        &self.assembly
    }
    /// Source attributes, also available for geometry that cannot be transferred.
    pub fn metadata(&self) -> &StepMetadata {
        &self.metadata
    }
    /// Access an entity by file identifier. Geometry has been scaled into
    /// model units. Attribute and PMI measures retain their declared units.
    pub fn entity(&self, id: u32) -> Result<&StepEntity> {
        instance(&self.data, id)
    }
    /// Try each root independently, including the root number with each
    /// success or diagnostic. Each result has its own model and handles.
    pub fn transfer_roots(&self) -> impl Iterator<Item = (u32, Result<StepDocument>)> + '_ {
        self.assembly
            .roots
            .iter()
            .copied()
            .map(|id| (id, self.transfer(&[id])))
    }
    /// Source entity name, including complex component names.
    pub fn entity_types(&self, id: u32) -> Result<Vec<&str>> {
        let e = instance(&self.data, id)?;
        if e.components.is_empty() {
            return Ok(vec![&e.type_name]);
        }
        let mut names: Vec<_> = e.components.keys().map(String::as_str).collect();
        names.sort_unstable();
        Ok(names)
    }
    /// Resolve the length and angle conversions applicable to an entity.
    pub fn units(&self, id: u32) -> Result<StepUnits> {
        self.units
            .by_entity
            .get(&id)
            .copied()
            .ok_or_else(|| Error::not_found(format!("unknown STEP #{id}")))
    }
    /// Transfer all items with an empty slice. Otherwise select by product,
    /// occurrence, representation, root or source shape ID. Every requested
    /// selection must match, and all selected bodies must pass validation.
    pub fn transfer(&self, selection: &[u32]) -> Result<StepDocument> {
        let mut assembly = self.assembly.clone();
        if !selection.is_empty() {
            for &id in selection {
                if !assembly.occurrences.iter().any(|o| o.matches(id)) {
                    let e = instance(&self.data, id)?;
                    if !shapes::selectable(e) {
                        return Err(Error::not_found(format!(
                            "STEP #{id} has no transferable shape"
                        )));
                    }
                    assembly.occurrences.push(StepOccurrence {
                        root: id,
                        path: Vec::new(),
                        product: None,
                        representation: None,
                        item: id,
                        transform: Frame::WORLD,
                        ancestors: Vec::new(),
                    });
                    assembly.roots.push(id);
                }
            }
            assembly
                .occurrences
                .retain(|o| selection.iter().any(|&id| o.matches(id)));
            let active: BTreeSet<_> = assembly.occurrences.iter().map(|o| o.root).collect();
            assembly.roots.retain(|id| active.contains(id));
        }
        let items: BTreeSet<_> = assembly.occurrences.iter().map(|o| o.item).collect();
        if items.is_empty() {
            return Err(Error::unsupported("no transferable STEP shapes"));
        }
        let mut model = Model::new(self.options.precision);
        let mut transfer = Transfer {
            extended: true,
            heal: self.options.healing.is_some(),
            ..Default::default()
        };
        let mut bodies = BTreeMap::new();
        for id in items {
            let body = self
                .transfer_item(&mut model, id, &mut transfer)
                .map_err(|e| Error::new(e.code(), format!("STEP item #{id}: {}", e.message())))?;
            transfer.map(id, EntityRef::Body(body));
            bodies.insert(id, body);
        }
        for occurrence in &assembly.occurrences {
            if let Some(&parent) = occurrence.ancestors.last()
                && instance(&self.data, parent)?.type_name == "GEOMETRIC_SET"
                && let Some(&body) = bodies.get(&occurrence.item)
            {
                transfer.map(parent, EntityRef::Body(body));
            }
        }
        Ok(StepDocument {
            model,
            assembly,
            bodies,
            metadata: self.metadata.clone(),
            contexts: self.units.contexts.clone(),
            sources: transfer.sources,
            vertex_loops: transfer.vertex_loops,
            repairs: transfer.repairs,
        })
    }
    fn transfer_item(&self, model: &mut Model, id: u32, state: &mut Transfer) -> Result<BodyId> {
        let body = shapes::item(model, &self.data, id, state)?;
        let u = self.units(id)?;
        let uncertainty = if self.options.use_file_tolerance {
            u.uncertainty
        } else {
            None
        };
        healing::tolerances(model, body, uncertainty, self.options.healing, state)?;
        if model.body(body)?.kind == BodyKind::Wire {
            shapes::check_wire(model, body)?;
        }
        let p = *model.precision();
        for (fin, carrier, surface) in std::mem::take(&mut state.attachments) {
            let u = self.units(surface)?;
            let result = pcurve::attach(
                model,
                &self.data,
                fin,
                carrier,
                surface,
                &p,
                (u.length, u.angle),
            );
            if let Ok(Some((source, curve))) = result {
                state.map(source, EntityRef::Fin(fin));
                state.map(curve, EntityRef::Fin(fin));
            } else if let Err(e) = result {
                if !state.heal
                    || !matches!(
                        e.code(),
                        ErrorCode::InvalidArgument
                            | ErrorCode::Unimplemented
                            | ErrorCode::Unsupported
                    )
                    || !pcurve::rebuild(model, fin)?
                {
                    return Err(e);
                }
                state.repairs.push(StepRepair::RebuiltPCurve(fin));
            } else if state.heal
                && model.fin_geometry(fin)?.is_none()
                && pcurve::rebuild(model, fin)?
            {
                state.repairs.push(StepRepair::RebuiltPCurve(fin));
            }
        }
        let report =
            gensolid_check::check_body(model, body, &gensolid_check::CheckOptions::default())?;
        if !report.faults.is_empty() {
            return Err(Error::invalid_argument(format!(
                "STEP body failed check_body: {:?}",
                report.faults
            )));
        }
        if report.unchecked != 0 {
            return Err(Error::unimplemented(format!(
                "{} geometric checks unavailable",
                report.unchecked
            )));
        }
        if model.body(body)?.kind == BodyKind::Solid {
            voids::validate_extended(model, body)?;
        }
        Ok(body)
    }
}

/// Parse and transfer a complete file. Use [`StepReader`] to select subtrees.
pub fn read_step(text: &str, options: StepOptions) -> Result<StepDocument> {
    StepReader::new(text, options)?.transfer(&[])
}
