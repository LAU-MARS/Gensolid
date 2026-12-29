//! Rendering-only adapter. Uses the shared 13006 wire definitions.
//! Embedded definitions are decoded from the actual stream.
//! Do not register this partial provider in the kernel importer.
use parasolid_core::{SchemaKey, SchemaProvider, SchemaTypeLookup, TypeDefinition};
use std::collections::BTreeMap;

pub(crate) struct PreviewBase(&'static BTreeMap<u16, TypeDefinition>);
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
    crate::automate::definitions().map(PreviewBase)
}
