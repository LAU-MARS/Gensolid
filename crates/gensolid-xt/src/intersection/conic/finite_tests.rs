//! Independent finite-plane-cut and spatial-trim examples.
use super::super::*;
use gensolid_geom::{BCurve, Cylinder, Plane};
use gensolid_topo::Sense;
use parasolid_core::brep::{self as xt, CurveGeometry, SourceNodeRef};
use proptest::prelude::*;
use std::f64::consts::TAU;

const P: Precision = Precision::DEFAULT;

fn supports(frame: Frame, r: f64, shift: f64, slope: f64) -> Result<[Surface; 2]> {
    let plane = Frame::from_axis(
        frame.origin() + frame.x() * shift,
        frame.x() + frame.z() * slope,
        &P,
    )?;
    Ok([
        Surface::Plane(Plane::new(plane)),
        Surface::Cylinder(Cylinder::new(frame, r, &P)?),
    ])
}

fn point(frame: Frame, r: f64, shift: f64, slope: f64, t: f64) -> Point3 {
    let x = shift - t * slope;
    frame.to_world(Vec3::new(x, (r * r - x * x).sqrt(), t))
}

#[test]
fn near_axial_cut_checks_branch_direction_and_size() -> Result<()> {
    let slope = P.angular() * 16.;
    let pair = supports(Frame::WORLD, 1., 0., slope)?;
    let pt = |t| point(Frame::WORLD, 1., 0., slope, t);
    let chart = [-1., 0., 1.].map(pt);
    let ends = [chart[0], chart[2]];
    assert!(matches!(
        intersect_surfaces(&pair[0], &pair[1], &P),
        Err(e) if e.code() == gensolid_core::ErrorCode::Unsupported
    ));
    let curve = select(pair.clone(), 1., &chart, ends, &P)?;
    assert!(matches!(curve, Curve::BCurve(_)));
    assert!(select(pair.clone(), -1., &chart, ends, &P).is_err());
    let mut other_side = chart;
    other_side[1].y = -other_side[1].y;
    assert!(select(pair.clone(), 1., &other_side, ends, &P).is_err());
    let mut wrong_limit = ends;
    wrong_limit[1].x += 2. * P.linear();
    assert!(select(pair.clone(), 1., &chart, wrong_limit, &P).is_err());
    let outside = [pt(0.), pt(P.size())];
    assert!(select(pair, 1., &outside, outside, &P).is_err());

    // An ordinary oblique cut retains its complete analytic ellipse.
    let pair = supports(Frame::WORLD, 1., 0., 0.5)?;
    let chart = [-1., 0., 1.].map(|t| point(Frame::WORLD, 1., 0., 0.5, t));
    let curve = select(pair, 1., &chart, [chart[0], chart[2]], &P)?;
    assert!(matches!(curve, Curve::Ellipse(_)));
    Ok(())
}

proptest! {
    #[test]
    fn finite_cylinder_arc_in_arbitrary_frames(
        azimuth in 0.0..TAU,
        tilt in 0.0..TAU,
        translation in prop::array::uniform3(-2.0..2.0),
        radius in 0.01f64..2.,
        relative_shift in -0.75f64..0.75,
        slope_factor in 0.01f64..0.9,
        reverse in any::<bool>(),
    ) {
        let (s, c) = azimuth.sin_cos();
        let (v, w) = tilt.sin_cos();
        let [x, y, z] = translation;
        let frame = Frame::new(Point3::new(x, y, z), Vec3::new(c*v,s*v,w), Vec3::new(-s,c,0.), &P)?;
        let shift = relative_shift * radius;
        let orientation = if reverse { -1. } else { 1. };
        let slope = orientation * slope_factor * radius / P.size();
        let mut pair = supports(frame, radius, shift, slope)?;
        if reverse {
            pair.swap(0, 1);
        }
        let chart = [-radius, 0., radius].map(|t| point(frame, radius, shift, slope, t));
        let curve = select(pair, orientation, &chart, [chart[0], chart[2]], &P)?;
        prop_assert!(matches!(curve, Curve::BCurve(_)));
        for i in 0..=16 {
            let e = curve.eval(f64::from(i) / 16.);
            let q = frame.to_local(e.point);
            prop_assert!((q.x.hypot(q.y) - radius).abs() < P.solver());
            prop_assert!((q.x + slope * q.z - shift).abs() < P.solver());
            prop_assert_eq!(dot(e.d1, frame.z()).sign(), Some(Sign::Positive));
        }
    }
}

fn source(name: &str, node_type: u16) -> SourceNodeRef {
    SourceNodeRef {
        node_index: 1,
        node_type,
        type_name: name.into(),
        node_id: None,
        byte_range: 0..1,
    }
}

#[test]
fn spatial_trim_requires_intersection_provenance_and_a_directed_subarc() -> Result<()> {
    // A rational parabola (t,t²,0) with a kernel domain independent
    // of the transmitted intersection parameters.
    let basis = BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(0.5, 0., 0.),
            Point3::new(1., 1., 0.),
        ],
        Some(vec![1.; 3]),
    )?;
    let mut store = GeomStore::new();
    let id = store.add_curve(Curve::BCurve(basis))?;
    let pt = |x| Vector3 { x, y: x * x, z: 0. };
    let section = CurveKind::Intersection {
        surfaces: [1, 2],
        chart: source("CHART", 40),
        chart_points: vec![pt(0.), pt(0.5), pt(1.)],
        start: source("LIMIT", 41),
        start_points: vec![pt(0.)],
        end: source("LIMIT", 41),
        end_points: vec![pt(1.)],
        intersection_data: None,
    };
    let trim = |start_point, end_point, start_parameter, end_parameter| CurveGeometry {
        id: 3,
        sense: xt::Sense::Positive,
        owner: None,
        source: source("TRIMMED_CURVE", 133),
        kind: CurveKind::Trimmed {
            basis_curve: 4,
            start_point,
            end_point,
            start_parameter,
            end_parameter,
        },
    };
    let recover =
        |g: &CurveGeometry, sense| crate::trim::carrier(g, &store, id, sense, Some(&section), &P);
    let g = trim(pt(0.25), pt(0.75), 0.1, 0.2);
    let reversed = trim(pt(0.75), pt(0.25), 0.2, 0.1);
    for (curve, _) in [
        recover(&g, Sense::Positive)?,
        recover(&reversed, Sense::Negative)?,
    ] {
        let r = curve.range();
        assert!((r.lo - 0.25).abs() < P.linear());
        assert!((r.hi - 0.75).abs() < P.linear());
    }
    assert!(crate::trim::carrier(&g, &store, id, Sense::Positive, None, &P).is_err());
    assert!(recover(&reversed, Sense::Positive).is_err());
    let mut off = pt(0.75);
    off.z = 2. * P.linear();
    for bad in [
        trim(pt(0.75), pt(0.25), 0.1, 0.2),
        trim(pt(0.25), pt(0.25), 0.1, 0.2),
        trim(pt(0.25), pt(1.25), 0.1, 0.2),
        trim(pt(0.25), off, 0.1, 0.2),
    ] {
        assert!(recover(&bad, Sense::Positive).is_err());
    }
    Ok(())
}
