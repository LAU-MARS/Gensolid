//! CPU-side display data. Geometry lives once per prototype in its local frame.

mod assembly;
pub mod camera;
mod mesh;
pub mod selection;

pub use assembly::{Occurrence, Prototype, Scene};
pub use mesh::Mesh;
