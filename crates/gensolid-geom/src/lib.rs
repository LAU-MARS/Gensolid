//! Geometry of the Gensolid kernel.
//!
//! The geometry classes mirror those of the Parasolid XT format so models round-trip
//! without approximation:
//!
//! | Kind       | Curves                          | Surfaces                                   |
//! |------------|---------------------------------|--------------------------------------------|
//! | Analytic   | line, circle, ellipse           | plane, cylinder, cone, sphere, torus       |
//! | Free-form  | B-curve (NURBS)                 | B-surface (NURBS)                          |
//! | Procedural | cylinder and torus sections | swept, spun; *planned:* offset, blend |
//!
//! Procedural geometry refers to other geometry by id, so all geometry lives in a
//! [`GeomStore`] and is evaluated through it.

pub mod backend;
pub mod certified_ssi;
pub mod curve;
mod cylinder_section;
pub mod cylindrical_offset;
pub mod intersect;
pub mod loft;
mod normal_offset;
pub use normal_offset::{NormalOffset, OffsetSection};
pub mod nurbs;
pub mod nurbs_bounds;
pub mod nurbs_curve_ops;
pub mod nurbs_intersect;
pub mod nurbs_surface_intersect;
mod paired_trace;
pub mod param;
mod patch_section;
mod project;
mod quadric_section;
mod rolling_ball;
pub mod rust_surface;
pub mod rust_surface_intersection;
#[cfg(feature = "solidcore")]
pub mod solidcore_backend;
pub mod store;
pub mod surface;
mod surface_trace;
mod torus_section;
pub mod translation_sweep;

pub use certified_ssi::{
    CertifiedCsRoot, CertifiedSsiBranch, CertifiedSsiResult, analytic_patch_to_bsurface,
    certify_nurbs_ssi, circle_to_bcurve, ellipse_to_bcurve, intersect_curve_surface_certified,
    intersect_surfaces_certified,
};
pub use curve::{Circle, ConicArc, Curve, CurveDerivs, Ellipse, Line, Ray};
pub use cylinder_section::CylinderSection;
pub use intersect::{
    IntersectionCase, IntersectionScore, IntersectionSet, analytic_intersection_score,
    intersect_curve_surface, intersect_surfaces, intersection_score,
};
pub use nurbs::{BCurve, BSurface};
pub use paired_trace::PairedTrace;
pub use param::ParamRange;
pub use patch_section::PatchSection;
pub use quadric_section::QuadricSection;
pub use rolling_ball::{BlendContact, BlendSection, RollingBall};
pub use store::{
    CurveId, CurveProjection, GeomStore, ProjectionKind, SurfaceId, SurfaceProjection,
};
pub use surface::{
    Cone, Cylinder, Plane, Sphere, Spindle, Spun, Surface, SurfaceDerivs, Swept, Torus,
};
pub use surface_trace::SurfaceTrace;
pub use torus_section::TorusSection;

#[cfg(test)]
mod robustness_tests;
