//! Parasolid XT (transmit file) support.
//!
//! XT is a first-class format for Gensolid: the data model is designed so that every XT
//! node maps onto a kernel entity without approximation. The format is published by
//! Siemens in the *Parasolid XT Format Reference* for the purpose of writing translators.
//!
//! Status:
//! - [`header`]: text header (`**PART1;` … `**END_OF_HEADER`) and the transmit preamble
//!   (modeller version, schema key). Read and write.
//! - [`tokens`]: tokenizer for the text node stream.
//! - [`import`]: schema-aware text and neutral-binary decoding, analytic and
//!   periodic spline carriers, topology mapping, and mandatory kernel validity checking.
//! - [`report`]: distinguishes checked, invalid, malformed, and unsupported files.
//! - [`preview`]: independent display-only sampling of XT edges, including
//!   curves not representable in a validated kernel model.
//!
//! The public ABC smoke sample exercises the exact Onshape 30.1 embedded schema
//! `SCH_3001168_30100_13006`. The AutoMate corpus uses the separately scoped
//! `SCH_3200170_32001_13006` adapter. These are reviewed subsets, and
//! general wire/acorn topology, variable-radius blends and some compound geometry
//! remain unsupported. A subset of constant-radius rolling-ball blends retains
//! both its spine and analytic contact curves.
//! For independent fin trims the importer retains both UV curves and requires an
//! exact spatial lift with a bounded discrepancy. Intersection charts select
//! branches of the support equations. They are never fitted into edge splines.
//! On the AutoMate schema, a failing independent spatial carrier may also
//! receive a replacement within its original tolerance. After same-type
//! repairs fail, a short circular trim may expose a cubic B-spline to
//! downstream users instead of a circle. The importer
//! retains the original carrier, bounds the replacement over the whole edge
//! and checks the directed trims and all bodies again before accepting it.
//! A successful import can therefore include a tolerance-bounded correction.
//! Passing the public smoke sample does not establish private benchmark coverage.

mod automate;
mod fins;
pub mod header;
pub mod import;
mod intersection;
mod poles;
pub mod preview;
mod preview_schema;
mod procedural;
mod reconcile;
pub mod report;
mod schema;
pub mod tokens;
mod trim;

pub use header::{TextFile, TextHeader, read_text, write_text_header};
pub use import::{XtImport, read_bytes, read_bytes_with_schema};
/// Exact schema-provider interfaces for callers with an external XT schema catalog.
pub use parasolid_core::{
    InMemorySchemaProvider, SchemaCatalogLimits, SchemaProvider, parse_schema_catalog,
};
pub use preview::{WirePreview, read_wire_preview};
pub use report::{
    XtStatus, XtValidityReport, validity_report, validity_report_bytes,
    validity_report_bytes_with_precision,
};
pub use tokens::{Token, TokenKind, tokenize};
