//! Intersections with a translated profile. Two copies of the profile,
//! with unchanged weights and a linear second basis, represent an exact
//! portion of the unbounded sweep. The chart only bounds its search domain.
use super::{dot, patch, unsupported};
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{BCurve, BSurface, Curve, Surface, circle_to_bcurve, ellipse_to_bcurve};
use gensolid_math::{Interval, Point3, Sign, Vec3};
use parasolid_core::brep::{BrepId, BrepModel, CurveKind, SurfaceKind};
use std::collections::BTreeMap;

mod planar;

pub(super) fn construction_only(model: &BrepModel, id: BrepId) -> bool {
    let spine = model.surfaces.iter().any(|s| {
        matches!(s.kind, SurfaceKind::BlendedEdge { spine_curve, start: None, end: None, .. } if spine_curve == id)
    });
    spine && !model.edges.iter().any(|e| e.curve == Some(id)) && !indirect_use(model, id)
}

fn indirect_use(model: &BrepModel, id: BrepId) -> bool {
    model.half_edges.iter().any(|e| e.curve == Some(id))
        || model
            .surfaces
            .iter()
            .any(|s| matches!(s.kind,SurfaceKind::Spun{profile,..} if profile==id))
        || model.curves.iter().any(|c| match c.kind {
            CurveKind::Trimmed { basis_curve, .. } => basis_curve == id,
            CurveKind::SurfaceParametric {
                parameter_curve,
                original_curve,
                ..
            } => parameter_curve == id || original_curve == Some(id),
            _ => false,
        })
}

/// An edge may use a strict subarc of the intersection chart. Retain
/// only its supported portion if all edge endpoints are on that portion.
/// No projected or extrapolated point is substituted for a vertex.
pub(super) fn finite_edge(
    model: &BrepModel,
    id: BrepId,
    pair: &[Surface; 2],
    orientation: f64,
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    if indirect_use(model, id)
        || model
            .surfaces
            .iter()
            .any(|s| matches!(s.kind,SurfaceKind::BlendedEdge{spine_curve,..} if spine_curve==id))
    {
        return Err(unsupported());
    }
    let curve = spine(pair, orientation, chart, limits, p)?;
    let Curve::OffsetSection(section) = &curve else {
        return Err(unsupported());
    };
    let mut found = false;
    for edge in model.edges.iter().filter(|e| e.curve == Some(id)) {
        found = true;
        for vertex in [edge.start_vertex, edge.end_vertex] {
            let id = vertex.ok_or_else(unsupported)?;
            let v = model
                .vertices
                .iter()
                .find(|v| v.id == id)
                .ok_or_else(unsupported)?;
            let q = &model
                .points
                .iter()
                .find(|q| q.id == v.point)
                .ok_or_else(unsupported)?
                .position;
            let q = Point3::new(q.x, q.y, q.z);
            let t = section.projected_limit(q, true, p)?;
            if section.eval(t).point.distance(q) > p.solver() {
                return Err(unsupported());
            }
        }
    }
    if !found {
        return Err(unsupported());
    }
    Ok(curve)
}

/// Some section charts use tangent continuations outside the finite
/// extrusion. Trim the construction path to its support. The original
/// chart directions and distances are retained for the inverse UV map.
pub(super) fn spine(
    pair: &[Surface; 2],
    orientation: f64,
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    let (surface, plane, sense) = match pair {
        [Surface::Offset(s), Surface::Plane(c)] => (s, *c, orientation),
        [Surface::Plane(c), Surface::Offset(s)] => (s, *c, -orientation),
        _ => return Err(unsupported()),
    };
    if !(2..=4096).contains(&chart.len())
        || chart[0].distance(limits[0]) > p.solver()
        || chart[chart.len() - 1].distance(limits[1]) > p.solver()
    {
        return Err(unsupported());
    }
    let d = surface.direction().ok_or_else(unsupported)?;
    let range = surface.ranges().0;
    let endpoints = match (dot(d, plane.frame().z()) * Interval::point(-sense)).sign() {
        Some(Sign::Positive) => [range.lo, range.hi],
        Some(Sign::Negative) => [range.hi, range.lo],
        _ => return Err(unsupported()),
    };
    let full = gensolid_geom::OffsetSection::new(surface, plane, endpoints, p)?;
    let mut points = chart.to_vec();
    for (index, first, q) in [(0, true, limits[0]), (chart.len() - 1, false, limits[1])] {
        let t = full.projected_limit(q, first, p)?;
        points[index] = full.eval(t).point;
    }
    let ends = [points[0], points[points.len() - 1]];
    offset_section(surface, plane, sense, &points, ends, p)
}

pub(super) fn offset_section(
    surface: &gensolid_geom::NormalOffset,
    plane: gensolid_geom::Plane,
    orientation: f64,
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    let d = surface.direction().ok_or_else(unsupported)?;
    // (Su × D) × N = -dot(D,N) * d(section)/du.
    let sign = match (dot(d, plane.frame().z()) * Interval::point(-orientation)).sign() {
        Some(Sign::Positive) => 1.,
        Some(Sign::Negative) => -1.,
        _ => return Err(unsupported()),
    };
    if !(2..=4096).contains(&chart.len())
        || chart[0].distance(limits[0]) > p.linear()
        || chart[chart.len() - 1].distance(limits[1]) > p.linear()
    {
        return Err(unsupported());
    }
    let project = |q: Point3| -> Result<f64> {
        if !q.is_finite() {
            return Err(unsupported());
        }
        let r = surface.project(q, p)?;
        if r.distance > p.linear() {
            return Err(unsupported());
        }
        Ok(r.u)
    };
    let [a, b] = [project(limits[0])?, project(limits[1])?];
    let section = gensolid_geom::OffsetSection::new(surface, plane, [a, b], p)?;
    let mut previous = None;
    for (j, &q) in chart.iter().enumerate() {
        let u = if j == 0 {
            a
        } else if j + 1 == chart.len() {
            b
        } else {
            project(q)?
        };
        let t = sign * u;
        if let Some(last) = previous
            && (Interval::point(t) - Interval::point(last)).sign() != Some(Sign::Positive)
        {
            return Err(unsupported());
        }
        previous = Some(t);
        let x = section.eval(t);
        if !x.point.is_finite()
            || !x.d1.is_finite()
            || !q.is_finite()
            || x.point.distance(q) > p.linear()
        {
            return Err(unsupported());
        }
    }
    for (t, q) in [section.range().lo, section.range().hi]
        .into_iter()
        .zip(limits)
    {
        if section.eval(t).point.distance(q) > p.linear() {
            return Err(unsupported());
        }
    }
    Ok(Curve::OffsetSection(Box::new(section)))
}

pub(super) fn resolve(
    model: &BrepModel,
    id: BrepId,
    sweeps: &BTreeMap<BrepId, (BrepId, Vec3)>,
    surfaces: [BrepId; 2],
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    let get = |id| {
        model
            .surfaces
            .iter()
            .find(|s| s.id == id)
            .ok_or_else(unsupported)
    };
    let (sweep, cut, swapped) = match surfaces.map(|id| sweeps.get(&id)) {
        [Some(s), None] => (s, get(surfaces[1])?, true),
        [None, Some(s)] => (s, get(surfaces[0])?, false),
        _ => return Err(unsupported()),
    };
    let (profile, d) = *sweep;
    let profile = model
        .curves
        .iter()
        .find(|c| c.id == profile)
        .ok_or_else(unsupported)?;
    let orientation = get(surfaces[0])?
        .sense
        .multiplier()
        .ok_or_else(unsupported)?
        * get(surfaces[1])?
            .sense
            .multiplier()
            .ok_or_else(unsupported)?;
    let reverse = swapped ^ orientation.is_sign_negative();
    let d = d
        .normalized(p.degenerate_length())
        .ok_or_else(unsupported)?;
    let cut = crate::import::surface(cut, p)?;
    let curve = crate::import::curve(profile, p)?;
    let spline = match curve {
        Curve::BCurve(c) => c,
        Curve::Circle(c) => circle_to_bcurve(&c)?.into_periodic(p)?,
        Curve::Ellipse(e) => ellipse_to_bcurve(&e)?.into_periodic(p)?,
        _ => return Err(unsupported()),
    };
    let sheet = strip(&spline, d, chart, limits, p)?;
    match patch::resolve(&sheet, &cut, reverse, chart, limits, p) {
        Err(e) if e.code() == gensolid_core::ErrorCode::Unimplemented => {
            if let Surface::Plane(plane) = cut
                && !sweeps.values().any(|&(c, _)| c == id)
                && let Ok(edge) = planar::edge(model, id, &spline, p)
                && let Ok(c) = edge.section(d, plane, reverse, chart, limits, p)
            {
                return Ok(Curve::BCurve(c));
            }
            Err(e)
        }
        other => other,
    }
}

fn strip(
    profile: &BCurve,
    d: Vec3,
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<BSurface> {
    let anchor = limits[0];
    if !anchor.is_finite() || !limits[1].is_finite() || chart.len() < 2 || chart.len() > 4096 {
        return Err(unsupported());
    }
    // The positive rational basis is a convex combination. Projecting its
    // poles bounds the projection of every generator origin. The difference
    // with the exact chart and limit bounds therefore encloses all witness V.
    let bounds = |points: &[Point3]| -> Result<Interval> {
        let mut span = dot(*points.first().ok_or_else(unsupported)? - anchor, d);
        for &q in points {
            if !q.is_finite() {
                return Err(Error::parse("invalid XT sweep support"));
            }
            span = span.hull(dot(q - anchor, d));
        }
        Ok(span)
    };
    let values = bounds(chart)?.hull(bounds(&limits)?) - bounds(profile.points())?;
    let pad = chart
        .iter()
        .map(|q| q.distance(anchor))
        .fold(p.linear(), f64::max);
    let lo = (values.lo() - pad).next_down();
    let hi = (values.hi() + pad).next_up();
    if !lo.is_finite()
        || !hi.is_finite()
        || (Interval::point(hi) - Interval::point(lo)).sign() != Some(Sign::Positive)
    {
        return Err(unsupported());
    }
    let points = profile
        .points()
        .iter()
        .flat_map(|&q| [q + d * lo, q + d * hi])
        .collect();
    let weights = profile
        .weights()
        .map(|w| w.iter().flat_map(|&v| [v, v]).collect());
    BSurface::new(
        profile.degree(),
        1,
        profile.knots().to_vec(),
        vec![lo, lo, hi, hi],
        profile.points().len(),
        2,
        points,
        weights,
    )?
    .with_periods(profile.range().periodic, false, p)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_geom::Plane;
    use gensolid_math::Frame;
    use proptest::prelude::*;

    const P: Precision = Precision::DEFAULT;

    #[test]
    fn section_rejects_off_tangent_limits_and_outside_interior_points() -> Result<()> {
        let c = BCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![
                Point3::ORIGIN,
                Point3::new(0.5, 0., 0.),
                Point3::new(1., 1., 0.),
            ],
            None,
        )?;
        let s = gensolid_geom::NormalOffset::swept(c, Vec3::Z, 0.125, &P)?;
        let plane = Plane::new(Frame::WORLD);
        let real = gensolid_geom::OffsetSection::new(&s, plane, [1., 0.], &P)?;
        let pair = [Surface::Offset(Box::new(s)), Surface::Plane(plane)];
        let (a, b) = (real.eval(-1.), real.eval(0.));
        let first = a.point - a.d1 * 0.25;
        let last = b.point + b.d1 * 0.25;
        let middle = real.eval(-0.5).point;
        let section = spine(&pair, 1., &[first, middle, last], [first, last], &P)?;
        assert!(section.eval(section.range().lo).point.distance(a.point) < P.solver());
        assert!(section.eval(section.range().hi).point.distance(b.point) < P.solver());
        let bad = first + Vec3::Z * P.linear();
        assert!(spine(&pair, 1., &[bad, middle, last], [bad, last], &P).is_err());
        let outside = b.point + b.d1 * 0.125;
        assert!(
            spine(
                &pair,
                1.,
                &[first, middle, outside, last],
                [first, last],
                &P
            )
            .is_err()
        );
        Ok(())
    }

    #[test]
    fn transverse_plane_section_keeps_orientation_and_checks_both_limits() -> Result<()> {
        let profile = BCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![
                Point3::ORIGIN,
                Point3::new(1., 1., 0.),
                Point3::new(2., 0., 0.),
            ],
            None,
        )?;
        let chart = [0.25, 0.5, 0.75].map(|u| profile.eval(u).point);
        let limits = [chart[0], chart[2]];
        let sheet = strip(&profile, Vec3::Z, &chart, limits, &P)?;
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let section = patch::resolve(&sheet, &plane, false, &chart, limits, &P)?;
        assert!(section.eval(section.range().lo).point.distance(chart[0]) < P.linear());
        assert!(section.eval(section.range().hi).point.distance(chart[2]) < P.linear());
        assert!(patch::resolve(&sheet, &plane, true, &chart, limits, &P).is_err());
        let wrong = [chart[0], chart[2] + Vec3::Z];
        assert!(patch::resolve(&sheet, &plane, false, &chart, wrong, &P).is_err());
        Ok(())
    }

    proptest! {
        #[test]
        fn rational_sweep_in_arbitrary_frame_preserves_both_derivatives(
            start in prop::array::uniform3(-2f64..2.),
            azimuth in 0.0..std::f64::consts::TAU,
            slope in -1f64..1.,
            weight in 0.25f64..4.,
            u in 0f64..1.,
            v in -2f64..2.,
        ){
            let [x,y,z]=start;
            let origin=Point3::new(x,y,z);
            let (s,c)=azimuth.sin_cos();
            let d=Vec3::new(s,c,slope).normalized(P.angular()).unwrap();
            let curve=BCurve::new(2,vec![0.,0.,0.,1.,1.,1.],vec![origin,origin+Vec3::X,origin+Vec3::Z],Some(vec![1.,weight,1.]))?;
            let limits=[origin-d*2.,origin+Vec3::Z+d*2.];
            let sheet=strip(&curve,d,&limits,limits,&P)?;
            let sample=sheet.eval(u,v);
            let generator=curve.eval(u);
            prop_assert!(sample.point.distance(generator.point+d*v)<P.solver());
            prop_assert!((sample.du-generator.d1).length()<P.solver());
            prop_assert!((sample.dv-d).length()<P.solver());
        }
    }
}
