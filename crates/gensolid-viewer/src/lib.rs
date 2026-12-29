//! Display-only geometry produced from the original CAD records.
//! Nothing in this crate is a source of topology for modelling operations.

#[cfg(feature = "native")]
pub mod import;
#[cfg(feature = "native")]
pub mod render;
pub mod scene;
pub mod xt_mesh;
