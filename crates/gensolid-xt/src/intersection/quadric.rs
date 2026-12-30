//! Select the cylindrical support first and preserve XT surface order.
use super::unsupported;
use gensolid_core::{Precision, Result};
use gensolid_geom::{Curve, QuadricSection, Surface};
use gensolid_math::Point3;

pub(super) fn section(
    a: &Surface,
    b: &Surface,
    orientation: f64,
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    let (c, other, swapped) = match (a, b) {
        (Surface::Cylinder(c), s) => (*c, s, false),
        (s, Surface::Cylinder(c)) => (*c, s, true),
        _ => return Err(unsupported()),
    };
    // A chart may start exactly at a turn. Any regular witness identifies
    // the same component. The caller checks the entire chart and both limits.
    let mut error = unsupported();
    for &seed in chart.iter().take(2).chain(chart.iter().rev().take(2)) {
        match QuadricSection::new(c, other, seed, orientation.is_sign_negative() ^ swapped, p) {
            Ok(curve) => return Ok(Curve::QuadricSection(Box::new(curve))),
            Err(e) => error = e,
        }
    }
    if let Surface::Torus(torus) = other
        && let Some(&seed) = chart.get(chart.len() / 2)
        && let Ok(arc) = QuadricSection::tangent_torus_arc(
            c,
            *torus,
            seed,
            limits,
            orientation.is_sign_negative() ^ swapped,
            p,
        )
    {
        return Ok(Curve::QuadricSection(Box::new(arc)));
    }
    Err(error)
}
