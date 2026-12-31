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
    if super::cliff::construction(geometry, source)? {
        return Ok(true);
    }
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
pub(crate) fn contact(
    source: &BrepModel,
    id: BrepId,
    sweeps: &BTreeMap<BrepId, (BrepId, Vec3)>,
    p: &Precision,
) -> Result<Option<Curve>> {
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
    // An explicit section cuts the blend itself. Only analytic spines
    // are resolved here, without recursively following adjacent blends.
    for index in 0..2 {
        if matches!(bounds[index].kind, SurfaceKind::BlendedEdge { .. })
            && matches!(
                bounds[1 - index].kind,
                SurfaceKind::Cylinder { .. } | SurfaceKind::Plane { .. }
            )
        {
            let blend = bounds[index];
            let SurfaceKind::BlendedEdge {
                spine_curve,
                start: None,
                end: None,
                ..
            } = blend.kind
            else {
                continue;
            };
            let spine = source
                .curves
                .iter()
                .find(|c| c.id == spine_curve)
                .ok_or_else(bad)?;
            let curve = match spine.kind {
                CurveKind::Ellipse { .. } => crate::import::curve(spine, p)?,
                CurveKind::Intersection { surfaces: pair, .. } => {
                    let [l, r] = [
                        surface_by_id(source, pair[0])?,
                        surface_by_id(source, pair[1])?,
                    ];
                    let extrusion = match (&l.kind, &r.kind) {
                        (
                            SurfaceKind::Offset { basis_surface, .. },
                            SurfaceKind::Cylinder { .. },
                        )
                        | (
                            SurfaceKind::Cylinder { .. },
                            SurfaceKind::Offset { basis_surface, .. },
                        ) => sweeps.contains_key(basis_surface),
                        _ => false,
                    };
                    if !extrusion
                        && !matches!(
                            (&l.kind, &r.kind),
                            (SurfaceKind::Plane { .. }, SurfaceKind::Cone { .. })
                                | (SurfaceKind::Cone { .. }, SurfaceKind::Plane { .. })
                                | (SurfaceKind::Cylinder { .. }, SurfaceKind::Cylinder { .. })
                        )
                    {
                        continue;
                    }
                    if extrusion {
                        crate::intersection::with_sweeps(source, spine_curve, sweeps, p)?
                    } else {
                        crate::intersection::resolve(source, spine_curve, p)?
                    }
                }
                _ => continue,
            };
            let mut store = GeomStore::new();
            let cid = store.add_curve(curve)?;
            let Surface::RollingBall(ball) = super::blend_for_traces(
                blend,
                source,
                &BTreeMap::from([(spine_curve, cid)]),
                &store,
                &crate::automate::Sweeps::default(),
                p,
            )?
            else {
                return Err(bad());
            };
            let cutter = crate::import::surface(bounds[1 - index], p)?;
            let point = |q: &Vector3| Point3::new(q.x, q.y, q.z);
            let mut points = chart_points.iter().map(point).collect::<Vec<_>>();
            if points.len() < 2 || points.iter().any(|q| !q.is_finite()) {
                return Err(bad());
            }
            // Check both chart junctions before including extra limits.
            for (e, lim) in [(points.len() - 1, end_points), (0, start_points)] {
                if !(1..=2).contains(&lim.len())
                    || lim.iter().any(|q| !point(q).is_finite())
                    || point(lim.last().ok_or_else(bad)?).distance(points[e]) > p.linear()
                {
                    return Err(bad());
                }
                if lim.len() == 1 {
                    points[e] = point(&lim[0])
                } else if e == 0 {
                    points.insert(0, point(&lim[0]))
                } else {
                    points.push(point(&lim[0]));
                }
            }
            let section = gensolid_geom::BlendSection::new(&ball, &cutter, &points, p)?;
            // XT applies curve sense separately in the topology mapper.
            // The ordered chart must already follow the sensed surface
            // normals in the transmitted order.
            let orientation = bounds[0].sense.multiplier().ok_or_else(bad)?
                * bounds[1].sense.multiplier().ok_or_else(bad)?;
            if section.follows_normal_cross() != (orientation.is_sign_positive() ^ (index == 1)) {
                return Err(bad());
            }
            return Ok(Some(Curve::BlendSection(Box::new(section))));
        }
    }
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
        && !same_extrusion(
            source,
            sweeps,
            supporting_surfaces[side],
            surfaces[1 - index],
            p,
        )?
        || !sweeps.contains_key(&surfaces[1 - index])
            && !matches!(
                bounds[1 - index].kind,
                SurfaceKind::Nurbs(_)
                    | SurfaceKind::Cylinder { .. }
                    | SurfaceKind::Plane { .. }
                    | SurfaceKind::Torus { .. }
                    | SurfaceKind::Cone { .. }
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
        if matches!(surface_by_id(source,s)?.kind, SurfaceKind::Offset{basis_surface,..}
            if sweeps.contains_key(&basis_surface)
                || matches!(surface_by_id(source, basis_surface)?.kind, SurfaceKind::Nurbs(_)))
        {
            continue;
        }
        if !matches!(
            surface_by_id(source, s)?.kind,
            SurfaceKind::Cylinder { .. }
                | SurfaceKind::Plane { .. }
                | SurfaceKind::Torus { .. }
                | SurfaceKind::Cone { .. }
        ) {
            return Err(bad());
        }
    }
    let mut store = GeomStore::new();
    let cid = store.add_curve(crate::intersection::with_sweeps(
        source,
        spine_curve,
        sweeps,
        p,
    )?)?;
    let curves = BTreeMap::from([(spine_curve, cid)]);
    let Surface::RollingBall(ball) = super::blend_for_traces(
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
    let trace = ball.contact(side == super::support_order(spine.sense)?[1])?;
    let point = |v: &Vector3| Point3::new(v.x, v.y, v.z);
    let mut points = chart_points.iter().map(point).collect::<Vec<_>>();
    if points.len() < 2 {
        return Err(bad());
    }
    // A two-point limit includes the true terminator followed by the
    // incident chart witness. Require both to lie on this oriented trace.
    for (index, limit) in [(points.len() - 1, end_points), (0, start_points)] {
        let [tip, witness] = limit.as_slice() else {
            if limit.len() != 1 {
                return Err(bad());
            }
            continue;
        };
        let witness = point(witness);
        if !witness.is_finite() || witness.distance(points[index]) > p.linear() {
            return Err(bad());
        }
        let actual = trace.eval(trace.parameter(witness)).point;
        if !actual.is_finite() || actual.distance(witness) > p.linear() {
            return Err(bad());
        }
        if index == 0 {
            points.insert(0, point(tip));
        } else {
            points.push(point(tip));
        }
    }
    let ends = [point(&start_points[0]), point(&end_points[0])];
    Ok(Some(Curve::BlendContact(Box::new(select(
        trace, ends, &points, p,
    )?))))
}

// A blend can name a rational subarc of the face's elliptic extrusion.
// Certify the entire homogeneous cubic against X² + Y² = W². Products
// are expressed in degree-six Bernstein form, hence the coefficient
// hull bounds the residual everywhere, including between witnesses.
fn same_extrusion(
    source: &BrepModel,
    sweeps: &BTreeMap<BrepId, (BrepId, Vec3)>,
    support: BrepId,
    face: BrepId,
    p: &Precision,
) -> Result<bool> {
    let (Some(&(local, d)), Some(&(whole, e))) = (sweeps.get(&support), sweeps.get(&face)) else {
        return Ok(false);
    };
    let get = |id| {
        crate::import::curve(
            source.curves.iter().find(|c| c.id == id).ok_or_else(bad)?,
            p,
        )
    };
    let (Curve::BCurve(c), Curve::Ellipse(ellipse)) = (get(local)?, get(whole)?) else {
        return Ok(false);
    };
    Ok(on_ellipse(&c, ellipse, d, e, p))
}

fn on_ellipse(
    c: &BCurve,
    ellipse: gensolid_geom::Ellipse,
    d: Vec3,
    e: Vec3,
    p: &Precision,
) -> bool {
    let f = ellipse.frame();
    let n = f.z();
    if !(d == n || d == -n)
        || !(e == n || e == -n)
        || c.degree() != 3
        || c.points().len() != 4
        || c.range().periodic
        || c.knots()
            .iter()
            .take(4)
            .any(|k| k.to_bits() != c.range().lo.to_bits())
        || c.knots()
            .iter()
            .skip(4)
            .any(|k| k.to_bits() != c.range().hi.to_bits())
    {
        return false;
    }
    let (a, b) = ellipse.radii();
    let i = Interval::point;
    let w = c.weights().unwrap_or(&[1.; 4]);
    let min = w.iter().copied().fold(f64::INFINITY, f64::min);
    let h = [0, 1, 2, 3].map(|k| {
        let q = c.points()[k];
        let o = f.origin();
        let dot = |axis: Vec3| {
            (i(q.x) - i(o.x)) * i(axis.x)
                + (i(q.y) - i(o.y)) * i(axis.y)
                + (i(q.z) - i(o.z)) * i(axis.z)
        };
        [
            dot(f.x()) * i(b) * i(w[k]),
            dot(f.y()) * i(a) * i(w[k]),
            i(a) * i(b) * i(w[k]),
        ]
    });
    let bin = [1., 3., 3., 1.];
    let mut poly = [i(0.); 7];
    for (j, [x, y, z]) in h.into_iter().enumerate() {
        for (k, [u, v, r]) in h.into_iter().enumerate() {
            poly[j + k] = poly[j + k] + (x * u + y * v - z * r) * i(bin[j]) * i(bin[k]);
        }
    }
    // |sqrt(F)-1| <= |F-1|. Radial projection onto the ellipse
    // costs at most max(a,b) times the normalized implicit residual.
    let allowed = i(p.solver()) * (i(min) * i(a) * i(b)).sqr();
    poly.into_iter()
        .zip([1., 6., 15., 20., 15., 6., 1.])
        .all(|(v, k)| {
            let err = i(v.lo().abs().max(v.hi().abs())) * i(a.max(b));
            (allowed * i(k) - err).sign() == Some(Sign::Positive)
        })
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
        let step = if trace.range().periodic {
            // The natural period of a spline section need not be 2π.
            let angle = d * (TAU / trace.range().period().ok_or_else(bad)?);
            angle.sin().atan2(angle.cos())
        } else {
            d
        };
        let positive = match Interval::point(step).sign() {
            Some(Sign::Positive) => true,
            Some(Sign::Negative) => false,
            _ => return Err(bad()),
        };
        if sign.replace(positive).is_some_and(|was| was != positive)
            || trace.range().periodic
                && (Interval::point(TAU * 0.5) - Interval::point(step.abs())).sign()
                    != Some(Sign::Positive)
        {
            return Err(bad());
        }
        travel += step.abs();
        last = t;
    }
    if trace.range().periodic
        && (Interval::point(TAU) + Interval::point(p.angular()) - Interval::point(travel)).sign()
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
    fn cubic_contact_requires_a_complete_elliptic_subarc() -> Result<()> {
        let p = Precision::DEFAULT;
        let ellipse = gensolid_geom::Ellipse::new(Frame::WORLD, 2., 1., &p)?;
        // Homogeneous degree elevation of a rational quarter ellipse.
        let w = std::f64::consts::SQRT_2;
        let k = w / (1. + w);
        let s = (1. + w) / 3.;
        let profile = |delta: f64| {
            BCurve::new(
                3,
                vec![0., 0., 0., 0., 1., 1., 1., 1.],
                vec![
                    Point3::new(2., 0., 0.),
                    Point3::new(2., k + delta, 0.),
                    Point3::new(2. * k, 1., 0.),
                    Point3::new(0., 1., 0.),
                ],
                Some(vec![1., s, s, 1.]),
            )
        };
        assert!(on_ellipse(&profile(0.)?, ellipse, Vec3::Z, -Vec3::Z, &p));
        assert!(!on_ellipse(&profile(0.)?, ellipse, Vec3::X, Vec3::Z, &p));
        assert!(!on_ellipse(&profile(0.25)?, ellipse, Vec3::Z, Vec3::Z, &p));
        Ok(())
    }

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
