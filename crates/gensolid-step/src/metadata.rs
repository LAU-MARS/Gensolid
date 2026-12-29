//! Attribute indices keyed by source entity number. The raw entity graph retains
//! presentation and semantic details outside these indices. Reading an external
//! declaration does not authorize opening the referenced resource.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use crate::parse::{Instance, Value};

type Entities = HashMap<u32, Instance>;

/// An explicit style assignment. Distinct face, edge and point assignments
/// remain separate so applications can decide their own rendering precedence.
#[derive(Clone, Debug, PartialEq)]
pub struct StepColor {
    /// STYLED_ITEM or overriding styled item.
    pub source: u32,
    /// Representation or representation item that receives the style.
    pub target: u32,
    /// COLOUR_RGB or pre-defined colour ID.
    pub color: u32,
    /// Red, green and blue component intensities in STEP order.
    pub rgb: [f64; 3],
}

/// A layer and the representation items assigned to it.
#[derive(Clone, Debug, PartialEq)]
pub struct StepLayer {
    /// PRESENTATION_LAYER_ASSIGNMENT.
    pub source: u32,
    /// Layer name.
    pub name: String,
    /// Layer description.
    pub description: String,
    /// Directly assigned representations or items.
    pub targets: Vec<u32>,
}

/// A value with its original unit reference. The numeric value stays in the
/// declared unit, including for PMI and non-length quantities such as density.
#[derive(Clone, Debug, PartialEq)]
pub struct StepMeasure {
    /// Measure entity.
    pub source: u32,
    /// STEP measure type when specified.
    pub kind: String,
    /// STEP numeric value before conversion.
    pub value: f64,
    /// Unit entity when specified.
    pub unit: Option<u32>,
}

/// A material designation or a property definition describing material.
#[derive(Clone, Debug, PartialEq)]
pub struct StepMaterial {
    /// Material designation or property definition.
    pub source: u32,
    /// Named product definition, shape or material aspect IDs.
    pub targets: Vec<u32>,
    /// Material name or property label.
    pub name: String,
    /// Description, when supplied.
    pub description: String,
    /// Explicit material measures, including density where supplied.
    pub measures: Vec<StepMeasure>,
}

/// Semantic dimension, datum, tolerance or presentation annotation. References
/// retain detail such as modifiers and datum systems in the original graph.
#[derive(Clone, Debug, PartialEq)]
pub struct StepPmi {
    /// STEP annotation or semantic entity.
    pub source: u32,
    /// Entity type, or most specific tolerance type for complex instances.
    pub kind: String,
    /// Identifier or name, when supplied.
    pub name: String,
    /// Description, when supplied.
    pub description: String,
    /// Shape aspects and geometry resolved via item-specific usages.
    pub targets: Vec<u32>,
    /// Linked STEP entities, including dimension representations.
    pub references: Vec<u32>,
    /// Values linked from this entity, in the units stated in the file.
    pub measures: Vec<StepMeasure>,
}

/// An external document declaration kept for a caller-controlled resolver.
#[derive(Clone, Debug, PartialEq)]
pub struct StepExternalReference {
    /// Source declaration.
    pub source: u32,
    /// STEP document or source identifier.
    pub identifier: String,
    /// Supplied filename or URI. No path normalization or file I/O is performed.
    pub location: String,
    /// Associated document or product records, when specified.
    pub targets: Vec<u32>,
}

/// Non-topological attributes, independent of how many component uses are
/// transferred. Keys and references always use the original Part 21 IDs.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StepMetadata {
    /// Non-empty names by STEP ID, including explicit NAME_ATTRIBUTE values.
    pub names: BTreeMap<u32, String>,
    /// Resolved styles.
    pub colors: Vec<StepColor>,
    /// Presentation layers.
    pub layers: Vec<StepLayer>,
    /// Material assignments and properties.
    pub materials: Vec<StepMaterial>,
    /// Semantic and presentation PMI records.
    pub pmi: Vec<StepPmi>,
    /// Declared external sources. Reading metadata never follows links.
    pub external_references: Vec<StepExternalReference>,
}

fn string(v: Option<&Value>) -> &str {
    match v {
        Some(Value::Str(s)) => s,
        Some(Value::Typed(_, args)) => string(args.first()),
        _ => "",
    }
}

fn id(v: Option<&Value>) -> Option<u32> {
    match v {
        Some(Value::Ref(i)) => Some(*i),
        Some(Value::Typed(_, args)) => id(args.first()),
        _ => None,
    }
}

fn refs(args: &[Value]) -> Vec<u32> {
    let mut out = Vec::new();
    for item in args {
        match item {
            Value::Ref(i) => out.push(*i),
            Value::List(items) | Value::Typed(_, items) => out.extend(refs(items)),
            _ => (),
        }
    }
    out
}

fn arguments<'a>(e: &'a Instance, kind: &str) -> Option<&'a [Value]> {
    if e.type_name == kind {
        Some(&e.args)
    } else {
        e.components.get(kind).map(Vec::as_slice)
    }
}

fn all_refs(e: &Instance) -> Vec<u32> {
    let mut out = refs(&e.args);
    for values in e.components.values() {
        out.extend(refs(values));
    }
    out.sort_unstable();
    out.dedup();
    out
}

fn display_name(e: &Instance) -> &str {
    let a = &e.args;
    match e.type_name.as_str() {
        "PRODUCT"
        | "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
        | "ASSEMBLY_COMPONENT_USAGE"
        | "DIMENSIONAL_SIZE"
        | "DOCUMENT"
        | "DOCUMENT_FILE" => {
            let name = string(a.get(1));
            if name.is_empty() {
                string(a.first())
            } else {
                name
            }
        }
        "COMPLEX" => [
            "REPRESENTATION_ITEM",
            "REPRESENTATION",
            "GEOMETRIC_TOLERANCE",
            "PRODUCT_DEFINITION_RELATIONSHIP",
        ]
        .iter()
        .find_map(|key| e.components.get(*key))
        .map_or("", |a| string(a.first())),
        _ => string(a.first()),
    }
}

fn rgb(e: &Instance) -> Option<[f64; 3]> {
    if let Some(a) = arguments(e, "COLOUR_RGB") {
        let [.., Value::Num(r), Value::Num(g), Value::Num(b)] = a else {
            return None;
        };
        let triple = [*r, *g, *b];
        return triple
            .iter()
            .all(|v| (0.0..=1.0).contains(v))
            .then_some(triple);
    }
    if !matches!(
        e.type_name.as_str(),
        "DRAUGHTING_PRE_DEFINED_COLOUR" | "PRE_DEFINED_COLOUR"
    ) {
        return None;
    }
    match string(e.args.first()).to_ascii_lowercase().as_str() {
        "red" => Some([1.0, 0.0, 0.0]),
        "green" => Some([0.0, 1.0, 0.0]),
        "blue" => Some([0.0, 0.0, 1.0]),
        "yellow" => Some([1.0, 1.0, 0.0]),
        "cyan" => Some([0.0, 1.0, 1.0]),
        "magenta" => Some([1.0, 0.0, 1.0]),
        "black" => Some([0.0, 0.0, 0.0]),
        "white" => Some([1.0, 1.0, 1.0]),
        _ => None,
    }
}

fn style(kind: &str) -> bool {
    kind.contains("STYLE") || kind == "PRESENTATION_STYLE_BY_CONTEXT"
}

fn colors(src: &Entities, source: u32, e: &Instance, out: &mut Vec<StepColor>) {
    let a = arguments(e, "STYLED_ITEM").unwrap_or(&e.args);
    let (styles, target) = match a {
        [Value::Str(_), Value::List(styles), target, ..] | [Value::List(styles), target, ..] => {
            (styles, target)
        }
        _ => return,
    };
    let Some(target) = id(Some(target)) else {
        return;
    };
    let mut pending = refs(styles);
    let mut seen = HashSet::new();
    while let Some(color) = pending.pop() {
        if !seen.insert(color) {
            continue;
        }
        let Some(record) = src.get(&color) else {
            continue;
        };
        if let Some(rgb) = rgb(record) {
            out.push(StepColor {
                source,
                target,
                color,
                rgb,
            });
        } else if style(&record.type_name) || record.components.keys().any(|s| style(s)) {
            pending.extend(all_refs(record));
        }
    }
}

fn measure(source: u32, e: &Instance) -> Option<StepMeasure> {
    let a = arguments(e, "MEASURE_WITH_UNIT").unwrap_or(&e.args);
    let (kind, value, unit) = match a {
        [Value::Typed(kind, args), Value::Ref(unit), ..] => {
            (kind.as_str(), args.first(), Some(*unit))
        }
        [Value::Num(_), Value::Ref(unit), ..] if e.type_name.ends_with("MEASURE_WITH_UNIT") => {
            (e.type_name.as_str(), a.first(), Some(*unit))
        }
        [Value::Str(_), Value::Num(_), Value::Ref(unit), ..]
            if e.type_name.ends_with("MEASURE_REPRESENTATION_ITEM") =>
        {
            (e.type_name.as_str(), a.get(1), Some(*unit))
        }
        [
            Value::Str(_),
            Value::Typed(kind, args),
            Value::Ref(unit),
            ..,
        ] => (kind.as_str(), args.first(), Some(*unit)),
        _ => return None,
    };
    let Some(Value::Num(number)) = value else {
        return None;
    };
    Some(StepMeasure {
        source,
        kind: kind.to_owned(),
        value: *number,
        unit,
    })
}

fn pmi(kind: &str) -> bool {
    kind.ends_with("_TOLERANCE")
        || kind.starts_with("GEOMETRIC_TOLERANCE_")
        || kind.starts_with("DIMENSIONAL_SIZE")
        || kind.starts_with("DIMENSIONAL_LOCATION")
        || kind.starts_with("DATUM_")
        || kind.starts_with("ANNOTATION_")
        || matches!(
            kind,
            "DATUM"
                | "DRAUGHTING_CALLOUT"
                | "TOLERANCE_ZONE"
                | "COMMON_DATUM"
                | "TOLERANCE_VALUE"
                | "SURFACE_TEXTURE_PARAMETER"
        )
}

fn pmi_name(e: &Instance) -> Option<&str> {
    if pmi(&e.type_name) {
        return Some(e.type_name.as_str());
    }
    e.components
        .keys()
        .map(String::as_str)
        .filter(|n| pmi(n))
        .min_by_key(|n| (!n.ends_with("_TOLERANCE"), *n == "GEOMETRIC_TOLERANCE", *n))
}

// Restrict traversal to records carrying quantities/labels. Following arbitrary
// inverse references here could import unrelated annotations from the same part.
fn details(src: &Entities, references: &[u32]) -> (Vec<StepMeasure>, Option<String>) {
    let mut pending = references.to_vec();
    let mut seen = HashSet::new();
    let mut measures = Vec::new();
    let mut description = None;
    while let Some(i) = pending.pop() {
        if !seen.insert(i) {
            continue;
        }
        let Some(e) = src.get(&i) else { continue };
        if let Some(m) = measure(i, e) {
            measures.push(m);
            continue;
        }
        if e.type_name == "DESCRIPTIVE_REPRESENTATION_ITEM" {
            let content = string(e.args.get(1));
            let label = string(e.args.first());
            let name = if content.is_empty() { label } else { content };
            if !name.is_empty() {
                description.get_or_insert_with(|| name.to_owned());
            }
        } else if matches!(
            e.type_name.as_str(),
            "REPRESENTATION"
                | "SHAPE_DIMENSION_REPRESENTATION"
                | "TOLERANCE_VALUE"
                | "VALUE_RANGE"
                | "MEASURE_REPRESENTATION_ITEM"
                | "COMPOUND_REPRESENTATION_ITEM"
                | "MATERIAL_PROPERTY_REPRESENTATION"
                | "PROPERTY_DEFINITION_REPRESENTATION"
                | "QUALIFIED_REPRESENTATION_ITEM"
        ) || e.components.contains_key("REPRESENTATION")
        {
            pending.extend(all_refs(e));
        }
    }
    measures.sort_by_key(|m| m.source);
    (measures, description)
}

#[derive(Default)]
struct Associations {
    representations: HashMap<u32, Vec<u32>>,
    geometry: HashMap<u32, Vec<u32>>,
    documents: HashMap<u32, Vec<u32>>,
}

impl Associations {
    fn collect(&mut self, e: &Instance) {
        let a = &e.args;
        match e.type_name.as_str() {
            "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION"
            | "MATERIAL_PROPERTY_REPRESENTATION"
            | "PROPERTY_DEFINITION_REPRESENTATION" => {
                if let (Some(key), Some(rep)) = (id(a.first()), id(a.get(1))) {
                    self.representations.entry(key).or_default().push(rep);
                }
            }
            "GEOMETRIC_ITEM_SPECIFIC_USAGE" | "ITEM_IDENTIFIED_REPRESENTATION_USAGE" => {
                if let (Some(key), Some(targets)) = (id(a.get(2)), a.get(4)) {
                    self.geometry
                        .entry(key)
                        .or_default()
                        .extend(refs(std::slice::from_ref(targets)));
                }
            }
            "APPLIED_DOCUMENT_REFERENCE" | "APPLIED_DOCUMENT_REFERENCE_WITH_ASSOCIATION" => {
                if let Some(doc) = id(a.first()) {
                    self.documents
                        .entry(doc)
                        .or_default()
                        .extend(refs(a.get(2..).unwrap_or_default()));
                }
            }
            _ => (),
        }
    }

    fn pmi_record(&self, src: &Entities, source: u32, e: &Instance, kind: &str) -> StepPmi {
        let mut references = all_refs(e);
        if let Some(reps) = self.representations.get(&source) {
            references.extend(reps);
        }
        let mut targets = BTreeSet::new();
        for &r in &references {
            if let Some(items) = self.geometry.get(&r) {
                targets.extend(items);
            }
            if let Some(t) = src.get(&r)
                && (t.type_name.ends_with("SHAPE_ASPECT")
                    || t.type_name.starts_with("DATUM")
                    || matches!(
                        t.type_name.as_str(),
                        "ADVANCED_FACE"
                            | "EDGE_CURVE"
                            | "VERTEX_POINT"
                            | "PRODUCT_DEFINITION_SHAPE"
                            | "DIMENSIONAL_SIZE"
                            | "DIMENSIONAL_LOCATION"
                    ))
            {
                targets.insert(r);
            }
        }
        if let Some(items) = self.geometry.get(&source) {
            targets.extend(items);
        }
        let (measures, _) = details(src, &references);
        let args = arguments(e, "GEOMETRIC_TOLERANCE").unwrap_or(&e.args);
        StepPmi {
            source,
            kind: kind.to_owned(),
            name: display_name(e).to_owned(),
            description: string(args.get(1)).to_owned(),
            targets: targets.into_iter().collect(),
            references,
            measures,
        }
    }

    fn material(&self, src: &Entities, source: u32, e: &Instance) -> Option<StepMaterial> {
        let name = display_name(e);
        let a = &e.args;
        let (targets, description) = match e.type_name.as_str() {
            "MATERIAL_DESIGNATION" | "MATERIAL_DESIGNATION_CHARACTERIZATION" => {
                (refs(a), String::new())
            }
            "MATERIAL_PROPERTY" | "PROPERTY_DEFINITION" => (refs(a), string(a.get(1)).to_owned()),
            _ => return None,
        };
        let reps = self
            .representations
            .get(&source)
            .map_or(&[][..], Vec::as_slice);
        let (measures, label) = details(src, reps);
        if e.type_name == "PROPERTY_DEFINITION"
            && !name.to_ascii_lowercase().contains("material")
            && !description.to_ascii_lowercase().contains("material")
        {
            return None;
        }
        Some(StepMaterial {
            source,
            targets,
            name: label.unwrap_or_else(|| name.to_owned()),
            description,
            measures,
        })
    }
}

pub(crate) fn extract(src: &Entities) -> StepMetadata {
    let mut out = StepMetadata::default();
    let mut links = Associations::default();
    let mut ids: Vec<_> = src.keys().copied().collect();
    ids.sort_unstable();
    let mut explicit = BTreeMap::new();
    for &key in &ids {
        let Some(e) = src.get(&key) else {
            continue;
        };
        links.collect(e);
        let name = display_name(e);
        if !name.is_empty() {
            if e.type_name == "NAME_ATTRIBUTE" {
                if let Some(target) = id(e.args.get(1)) {
                    explicit.insert(target, name.to_owned());
                }
            } else {
                out.names.insert(key, name.to_owned());
            }
        }
    }
    out.names.extend(explicit);
    for source in ids {
        let Some(e) = src.get(&source) else {
            continue;
        };
        let a = &e.args;
        match e.type_name.as_str() {
            "STYLED_ITEM"
            | "OVER_RIDING_STYLED_ITEM"
            | "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM" => {
                colors(src, source, e, &mut out.colors)
            }
            "PRESENTATION_LAYER_ASSIGNMENT" | "PRESENTATION_LAYER_USAGE" if a.len() >= 3 => {
                out.layers.push(StepLayer {
                    source,
                    name: string(a.first()).to_owned(),
                    description: string(a.get(1)).to_owned(),
                    targets: refs(a.get(2..).unwrap_or_default()),
                });
            }
            "DOCUMENT"
            | "DOCUMENT_FILE"
            | "EXTERNAL_SOURCE"
            | "EXTERNALLY_DEFINED_ITEM"
            | "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT" => {
                let identifier = string(a.first());
                let location = if matches!(e.type_name.as_str(), "DOCUMENT" | "DOCUMENT_FILE")
                    && !string(a.get(1)).is_empty()
                {
                    string(a.get(1))
                } else {
                    identifier
                };
                let targets = links.documents.remove(&source).unwrap_or_else(|| refs(a));
                out.external_references.push(StepExternalReference {
                    source,
                    identifier: identifier.to_owned(),
                    location: location.to_owned(),
                    targets,
                });
            }
            _ if e.components.contains_key("STYLED_ITEM") => {
                colors(src, source, e, &mut out.colors)
            }
            _ => (),
        }
        if let Some(m) = links.material(src, source, e) {
            out.materials.push(m);
        }
        if let Some(kind) = pmi_name(e) {
            out.pmi.push(links.pmi_record(src, source, e, kind));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse::parse_data;
    use gensolid_core::Result;

    #[test]
    fn styles_material_and_tolerance_keep_their_source_links() -> Result<()> {
        let src = parse_data(
            "DATA;
            #1=PRODUCT('id','Housing','',());
            #2=ADVANCED_FACE('',(),#1,.T.);
            #3=NAME_ATTRIBUTE('Bearing seat',#2);
            #4=STYLED_ITEM('',(#5),#2);
            #5=PRESENTATION_STYLE_ASSIGNMENT((#6));
            #6=SURFACE_STYLE_USAGE(.BOTH.,#7);
            #7=SURFACE_SIDE_STYLE('',(#8));
            #8=SURFACE_STYLE_FILL_AREA(#9);
            #9=FILL_AREA_STYLE('',(#10));
            #10=FILL_AREA_STYLE_COLOUR('',#11);
            #11=COLOUR_RGB('',0.2,0.3,0.4);
            #12=PRESENTATION_LAYER_ASSIGNMENT('machined','',(#2));
            #13=PROPERTY_DEFINITION('material property','',#1);
            #14=PROPERTY_DEFINITION_REPRESENTATION(#13,#15);
            #15=REPRESENTATION('material',(#16),#1);
            #16=DESCRIPTIVE_REPRESENTATION_ITEM('material name','AISI 4140');
            #17=SHAPE_ASPECT('seat','',#1,.T.);
            #18=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#17,#15,#2);
            #19=(GEOMETRIC_TOLERANCE('form','',#20,#17) FLATNESS_TOLERANCE());
            #20=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.25),#21);
            #21=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
            #22=DIMENSIONAL_SIZE(#17,'diameter');
            #23=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#22,#24);
            #24=SHAPE_DIMENSION_REPRESENTATION('',(#25),#1);
            #25=(LENGTH_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM()
                 MEASURE_WITH_UNIT(LENGTH_MEASURE(25.),#21) REPRESENTATION_ITEM('nominal'));
            #26=EXTERNAL_SOURCE(IDENTIFIER('part-1.stp'));
            ENDSEC;",
        )?;
        let m = extract(&src);
        assert_eq!(m.names[&1], "Housing");
        assert_eq!(m.names[&2], "Bearing seat");
        assert_eq!(m.layers[0].targets, vec![2]);
        assert_eq!(
            m.colors,
            vec![StepColor {
                source: 4,
                target: 2,
                color: 11,
                rgb: [0.2, 0.3, 0.4]
            }]
        );
        assert_eq!(m.materials[0].name, "AISI 4140");
        assert_eq!(m.materials[0].targets, vec![1]);
        assert_eq!(m.pmi.len(), 2);
        assert_eq!(m.pmi[0].kind, "FLATNESS_TOLERANCE");
        assert_eq!(m.pmi[0].targets, vec![2, 17]);
        assert_eq!(
            m.pmi[0].measures,
            vec![StepMeasure {
                source: 20,
                kind: "LENGTH_MEASURE".to_owned(),
                value: 0.25,
                unit: Some(21)
            }]
        );
        assert_eq!(
            m.pmi[1].measures,
            vec![StepMeasure {
                source: 25,
                kind: "LENGTH_MEASURE".to_owned(),
                value: 25.0,
                unit: Some(21)
            }]
        );
        assert_eq!(m.external_references[0].location, "part-1.stp");
        Ok(())
    }
}
