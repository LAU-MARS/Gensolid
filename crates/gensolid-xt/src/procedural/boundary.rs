//! Resolve a blend-bound construction by its exact contact trace. There
//! is no geometric face associated with the construction itself.
//! See XT Format Reference (April 2008), printed pp. 63–64.

use super::*;
use gensolid_geom::BlendContact;
use std::f64::consts::TAU;

fn bad() -> Error {
    Error::unimplemented("unsupported XT blend-bound intersection")
}

fn surface_by_id(source: &BrepModel, id: BrepId) -> Result<&SurfaceGeometry> {
    source
        .surfaces
        .iter()
        .find(|s| s.id == id)
        .ok_or_else(|| Error::parse("missing XT blend surface"))
}

/// Only a construction used solely to name a checked contact edge can
/// have no independent surface geometry in the resulting model.
pub(crate) fn construction_bound(source: &BrepModel, geometry: &SurfaceGeometry) -> Result<bool> {
    if !matches!(geometry.kind, SurfaceKind::BlendBoundary { .. }) {
        return Ok(false);
    }
    let id = geometry.id;
    if source.faces.iter().any(|f| f.surface == Some(id))
        || source.surfaces.iter().any(|s| match s.kind {
            SurfaceKind::Offset { basis_surface, .. } => basis_surface == id,
            SurfaceKind::BlendedEdge {
                supporting_surfaces,
                boundary_surfaces,
                ..
            } => supporting_surfaces.contains(&id) || boundary_surfaces.contains(&Some(id)),
            SurfaceKind::BlendBoundary { blend_surface, .. } => blend_surface == id,
            _ => false,
        })
    {
        return Err(bad());
    }
    let mut used = false;
    for c in &source.curves {
        match c.kind {
            CurveKind::SurfaceParametric { surface, .. } if surface == id => return Err(bad()),
            CurveKind::Intersection { surfaces, .. } if surfaces.contains(&id) => {
                used = true;
            }
            _ => {}
        }
    }
    if !used {
        return Err(bad());
    }
    Ok(true)
}

/// Resolve the two analytic supports first, without ever following an
/// unrestricted graph of intersection and blend references.
pub(crate) fn contact(source: &BrepModel, id: BrepId, p: &Precision) -> Result<Option<Curve>> {
    let geometry = source.curves.iter().find(|c| c.id == id).ok_or_else(bad)?;
    let CurveKind::Intersection {
        surfaces,
        chart_points,
        start_points,
        end_points,
        ..
    } = &geometry.kind
    else {
        return Ok(None);
    };
    let bounds = [
        surface_by_id(source, surfaces[0])?,
        surface_by_id(source, surfaces[1])?,
    ];
    let Some(index) = bounds
        .iter()
        .position(|s| matches!(s.kind, SurfaceKind::BlendBoundary { .. }))
    else {
        return Ok(None);
    };
    let SurfaceKind::BlendBoundary {
        boundary_index,
        blend_surface,
    } = bounds[index].kind
    else {
        return Err(bad());
    };
    let blend = surface_by_id(source, blend_surface)?;
    let SurfaceKind::BlendedEdge {
        supporting_surfaces,
        spine_curve,
        start: None,
        end: None,
        ..
    } = blend.kind
    else {
        return Err(bad());
    };
    // XT numbers the construction records opposite their supporting faces.
    let side = match boundary_index {
        0 => 1,
        1 => 0,
        _ => return Err(bad()),
    };
    if supporting_surfaces[side] != surfaces[1 - index]
        || !matches!(
            bounds[1 - index].kind,
            SurfaceKind::Cylinder { .. } | SurfaceKind::Plane { .. } | SurfaceKind::Torus { .. }
        )
    {
        return Err(bad());
    }
    let spine = source
        .curves
        .iter()
        .find(|c| c.id == spine_curve)
        .ok_or_else(bad)?;
    let CurveKind::Intersection { surfaces: pair, .. } = spine.kind else {
        return Err(bad());
    };
    for s in pair {
        if !matches!(
            surface_by_id(source, s)?.kind,
            SurfaceKind::Cylinder { .. } | SurfaceKind::Plane { .. } | SurfaceKind::Torus { .. }
        ) {
            return Err(bad());
        }
    }
    let mut store = GeomStore::new();
    let cid = store.add_curve(crate::intersection::resolve(source, spine_curve, p)?)?;
    let curves = BTreeMap::from([(spine_curve, cid)]);
    let Surface::RollingBall(ball) = super::blend(
        blend,
        source,
        &curves,
        &store,
        &crate::automate::Sweeps::default(),
        p,
    )?
    else {
        return Err(bad());
    };
    let trace = ball.contact((side == 1) ^ (spine.sense == Sense::Negative))?;
    let ([a], [b]) = (start_points.as_slice(), end_points.as_slice()) else {
        return Err(bad());
    };
    let point = |v: &Vector3| Point3::new(v.x, v.y, v.z);
    let ends = [point(a), point(b)];
    let points = chart_points.iter().map(point).collect::<Vec<_>>();
    Ok(Some(Curve::BlendContact(Box::new(select(
        trace, ends, &points, p,
    )?))))
}

// Unlike an ordinary section the construction has no independent normal.
// Its ordered chart determines the orientation of the exact trace.
fn select(
    trace: BlendContact,
    limits: [Point3; 2],
    points: &[Point3],
    p: &Precision,
) -> Result<BlendContact> {
    if points.len() < 2
        || points[0].distance(limits[0]) > p.linear()
        || points[points.len() - 1].distance(limits[1]) > p.linear()
    {
        return Err(bad());
    }
    for &q in limits.iter().chain(points) {
        let witness = trace.eval(trace.parameter(q)).point;
        if !q.is_finite() || !witness.is_finite() || witness.distance(q) > p.linear() {
            return Err(bad());
        }
    }
    let mut travel = 0.;
    let mut sign = None;
    let mut last = trace.parameter(limits[0]);
    for (i, &q) in points.iter().enumerate().skip(1) {
        let t = if i + 1 == points.len() {
            trace.parameter(limits[1])
        } else {
            trace.parameter(q)
        };
        let d = t - last;
        let step = d.sin().atan2(d.cos());
        let positive = match Interval::point(step).sign() {
            Some(Sign::Positive) => true,
            Some(Sign::Negative) => false,
            _ => return Err(bad()),
        };
        if sign.replace(positive).is_some_and(|was| was != positive)
            || (Interval::point(TAU * 0.5) - Interval::point(step.abs())).sign()
                != Some(Sign::Positive)
        {
            return Err(bad());
        }
        travel += step.abs();
        last = t;
    }
    if (Interval::point(TAU) + Interval::point(p.angular()) - Interval::point(travel)).sign()
        != Some(Sign::Positive)
    {
        return Err(bad());
    }
    Ok(if sign.ok_or_else(bad)? {
        trace
    } else {
        trace.reversed()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_geom::{CylinderSection, RollingBall};

    #[test]
    fn chart_selects_one_directed_contact_only() -> Result<()> {
        let p = Precision::DEFAULT;
        let f = Frame::from_axis(Point3::ORIGIN, Vec3::Y, &p)?;
        let seed = Point3::new(3., 0., 4.);
        let spine = CylinderSection::new(
            Cylinder::new(Frame::WORLD, 3., &p)?,
            Cylinder::new(f, 5., &p)?,
            seed,
            false,
            &p,
        )?;
        let supports = [
            Cylinder::new(Frame::WORLD, 2., &p)?,
            Cylinder::new(f, 4., &p)?,
        ];
        let patch = RollingBall::on_cylinders(&spine, supports, [1., 1.], &p)?;
        let edge = patch.contact(false)?;
        let mut chart: Vec<_> = (0..=8)
            .map(|i| edge.eval(-TAU * f64::from(i) / 8.).point)
            .collect();
        let ends = [chart[0]; 2];
        let directed = select(edge.clone(), ends, &chart, &p)?;
        assert!(
            directed
                .eval(0.)
                .d1
                .dot(edge.eval(0.).d1)
                .is_sign_negative()
        );
        let double: Vec<_> = chart.iter().chain(chart.iter().skip(1)).copied().collect();
        assert!(select(edge.clone(), ends, &double, &p).is_err());
        chart.swap(2, 3);
        assert!(select(edge.clone(), ends, &chart, &p).is_err());
        chart.swap(2, 3);
        chart[1] = patch.contact(true)?.eval(-TAU / 8.).point;
        assert!(select(edge, ends, &chart, &p).is_err());
        Ok(())
    }
}
