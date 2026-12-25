//! Rendering-only adapter. Field layouts come from parasolid-core 0.3.7's
//! 13006 base tables. Embedded definitions are decoded from the actual stream.
//! Do not register this partial provider in the kernel importer.
use parasolid_core::schema::profiles;
use parasolid_core::{
    FieldDefinition, FieldType, SchemaKey, SchemaProvider, SchemaTypeLookup, TypeDefinition,
};
use std::collections::BTreeMap;

pub(crate) struct PreviewBase(BTreeMap<u16, TypeDefinition>);
impl SchemaProvider for PreviewBase {
    fn supports_schema_key(&self, key: &SchemaKey) -> bool {
        matches!(key.raw(), crate::automate::KEY | crate::schema::ABC_KEY)
    }
    fn contains_schema(&self, schema: &str) -> bool {
        schema == "13006"
    }
    fn type_definition(&self, schema: &str, kind: u16) -> Option<&TypeDefinition> {
        self.contains_schema(schema)
            .then(|| self.0.get(&kind))
            .flatten()
    }
    fn lookup_type(&self, schema: &str, kind: u16) -> SchemaTypeLookup<'_> {
        if !self.contains_schema(schema) {
            return SchemaTypeLookup::Unknown;
        }
        if let Some(definition) = self.0.get(&kind) {
            SchemaTypeLookup::Defined(definition)
        } else if kind > 184 || kind == 176 {
            SchemaTypeLookup::Absent
        } else {
            SchemaTypeLookup::PresentUnsupported
        }
    }
}
pub(crate) fn base() -> Result<PreviewBase, parasolid_core::ParseError> {
    let mut defs = BTreeMap::new();
    for profile in [
        profiles::onshape_sch37102_13006()?,
        profiles::icad_sch30000_13006()?,
    ]
    .into_iter()
    .chain(profiles::icad_legacy_13006()?)
    {
        for t in profile.definitions() {
            defs.entry(t.node_type).or_insert_with(|| t.clone());
        }
    }
    defs.insert(67, crate::automate::sweep_definition());
    // Helical form metadata for B-splines in AutoMate #57 and #128.
    // The actual edge samples come from their spline control points.
    use FieldType::{Character, Double, Vector};
    let metadata = |fields: [(&str, FieldType); 8]| {
        fields
            .into_iter()
            .map(|(name, field_type)| FieldDefinition {
                name: name.into(),
                field_type,
                pointer_class: 0,
                element_count: 0,
                transmitted: true,
            })
            .collect()
    };
    let helix = metadata([
        ("axis_point", Vector),
        ("axis_direction", Vector),
        ("start", Vector),
        ("sense", Character),
        ("first", Double),
        ("last", Double),
        ("pitch", Double),
        ("accuracy", Double),
    ]);
    defs.insert(
        184,
        TypeDefinition::from_fields(
            184,
            "preview_helix",
            "AutoMate helix metadata framing",
            helix,
            parasolid_core::SchemaSource::Base,
        ),
    );
    let helical_surface = metadata([
        ("axis_point", Vector),
        ("axis_direction", Vector),
        ("sense", Character),
        ("first", Double),
        ("last", Double),
        ("pitch", Double),
        ("radius", Double),
        ("accuracy", Double),
    ]);
    defs.insert(
        163,
        TypeDefinition::from_fields(
            163,
            "preview_helical_surface",
            "AutoMate helical surface metadata framing",
            helical_surface,
            parasolid_core::SchemaSource::Base,
        ),
    );
    Ok(PreviewBase(defs))
}
