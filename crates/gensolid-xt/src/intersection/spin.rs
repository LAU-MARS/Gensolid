//! Exact tensor chart for regular sections of a revolved rational profile.
//! The UV coordinate of a circular arc here is rational rather than an
//! angle. Only the intersection solver sees this chart. The face and its
//! PCurves retain their native profile/angle parameterization.
use super::unsupported;
use gensolid_core::{Precision, Result};
use gensolid_geom::{BCurve, BSurface, Curve, GeomStore, Surface, nurbs_curve_ops::arc};
use gensolid_math::{Point3, Vec3};
use parasolid_core::brep::{BrepModel, SurfaceGeometry, SurfaceKind};
use std::collections::BTreeMap;
use std::f64::consts::PI;

fn tensor(c: &BCurve, origin: Point3, axis: Vec3, phase: f64, p: &Precision) -> Result<BSurface> {
    let unit = arc(Point3::ORIGIN, 1., [-PI, PI], p)?;
    let (sn, cs) = phase.sin_cos();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    let w = unit.weights().ok_or_else(unsupported)?;
    for (i, &q) in c.points().iter().enumerate() {
        let v = q - origin;
        let z = axis * v.dot(axis);
        let x = v - z;
        let y = axis.cross(v);
        let scale = c.weights().map_or(1., |w| w[i]);
        for (r, &a) in unit.points().iter().zip(w) {
            poles.push(origin + z + x * (r.x * cs - r.y * sn) + y * (r.x * sn + r.y * cs));
            weights.push(scale * a);
        }
    }
    BSurface::new(
        c.degree(),
        unit.degree(),
        c.knots().to_vec(),
        unit.knots().to_vec(),
        c.points().len(),
        unit.points().len(),
        poles,
        Some(weights),
    )?
    .with_periods(c.range().periodic, true, p)
}

pub(super) fn chart(
    model: &BrepModel,
    s: &SurfaceGeometry,
    seed: Point3,
    p: &Precision,
) -> Result<BSurface> {
    let SurfaceKind::Spun { profile, .. } = s.kind else {
        return Err(unsupported());
    };
    let base = model
        .curves
        .iter()
        .find(|c| c.id == profile)
        .ok_or_else(unsupported)?;
    let mut store = GeomStore::new();
    let cid = store.add_curve(crate::import::curve(base, p)?)?;
    let Surface::Spun(spin) =
        crate::procedural::surface(s, model, &BTreeMap::from([(profile, cid)]), &mut store, p)?
    else {
        return Err(unsupported());
    };
    let sid = store.add_surface(Surface::Spun(spin))?;
    let mark = store.project_to_surface(sid, seed, p)?;
    if mark.distance > p.linear() {
        return Err(unsupported());
    }
    let spline;
    let profile = store.curve(spin.profile)?;
    let c = match profile {
        Curve::BCurve(c) => c,
        Curve::Circle(c) => {
            spline = gensolid_geom::circle_to_bcurve(c)?.into_periodic(p)?;
            &spline
        }
        Curve::Ellipse(e) => {
            spline = gensolid_geom::ellipse_to_bcurve(e)?.into_periodic(p)?;
            &spline
        }
        Curve::ConicArc(arc) => {
            let r = profile.range();
            spline = crate::procedural::limit_profile(
                &Curve::Ellipse(*arc.ellipse()),
                Some(r.lo),
                Some(r.hi),
                p,
            )?
            .ok_or_else(unsupported)?;
            &spline
        }
        _ => return Err(unsupported()),
    };
    tensor(c, spin.axis_origin, spin.axis_direction, mark.v, p)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spun_rational_profile_keeps_radius_height_and_orientation() -> Result<()> {
        let p = Precision::DEFAULT;
        let c = BCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![
                Point3::new(2., 0., 0.),
                Point3::new(3., 1., 1.),
                Point3::new(1., 0., 2.),
            ],
            Some(vec![1., 0.5, 1.]),
        )?;
        let a = Point3::new(1., -1., 2.);
        let patch = tensor(&c, a, Vec3::Z, 0.75, &p)?;
        let r = patch.ranges().1;
        for j in 0..=12 {
            let u = f64::from(j) / 12.;
            let orig = c.eval(u).point - a;
            for k in 0..=16 {
                let q = patch.eval(u, r.lo + (r.hi - r.lo) * f64::from(k) / 16.);
                let v = q.point - a;
                assert!((orig.z - v.z).abs() < p.solver());
                assert!((orig.length() - v.length()).abs() < p.solver());
                assert!(Vec3::Z.cross(v).dot(q.dv) > 0.);
            }
        }
        Ok(())
    }
}
