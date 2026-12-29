//! Intersections with a translated profile. Two copies of the profile,
//! with unchanged weights and a linear second basis, represent an exact
//! portion of the unbounded sweep. The chart only bounds its search domain.
use super::{dot, patch, unsupported};
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{BCurve, BSurface, Curve, circle_to_bcurve, ellipse_to_bcurve};
use gensolid_math::{Interval, Point3, Sign, Vec3};
use parasolid_core::brep::{BrepId, BrepModel};
use std::collections::BTreeMap;

pub(super) fn resolve(
    model: &BrepModel,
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
    patch::resolve(&sheet, &cut, reverse, chart, limits, p)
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
    use gensolid_geom::{Plane, Surface};
    use gensolid_math::Frame;
    use proptest::prelude::*;

    const P: Precision = Precision::DEFAULT;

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
