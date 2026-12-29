use super::*;
use gensolid_geom::{Cone, Plane, Sphere, Torus};
use proptest::prelude::*;
use std::f64::consts::{FRAC_PI_4, TAU};

const P: Precision = Precision::DEFAULT;

fn cone(frame: Frame) -> Result<Surface> {
    Ok(Surface::Cone(Cone::new(frame, 0., FRAC_PI_4, &P)?))
}

fn plane(point: Point3, normal: Vec3) -> Result<Surface> {
    Ok(Surface::Plane(Plane::new(Frame::from_axis(
        point, normal, &P,
    )?)))
}

fn select_chart(pair: [Surface; 2], orientation: f64, chart: &[Point3]) -> Result<Curve> {
    let first = *chart.first().ok_or_else(unsupported)?;
    let last = *chart.last().ok_or_else(unsupported)?;
    select(pair, orientation, chart, [first, last], &P)
}

#[test]
fn parabola_with_reversed_support_sense() -> Result<()> {
    let pair = [
        plane(Point3::new(2., 0., 0.), Vec3::X + Vec3::Z)?,
        cone(Frame::WORLD)?,
    ];
    let chart = [1., 0., -1.].map(|y| Point3::new(1. - y * y / 4., y, 1. + y * y / 4.));
    assert!(select_chart(pair.clone(), 1., &chart).is_err());
    let Curve::BCurve(arc) = select_chart(pair, -1., &chart)? else {
        return Err(unsupported());
    };
    for i in 0..=16 {
        let q = arc.eval(f64::from(i) / 16.);
        assert!(q.d1.y.is_sign_negative());
        assert!((q.point.x + q.point.z - 2.).abs() < P.solver());
        assert!((q.point.x.hypot(q.point.y) - q.point.z).abs() < P.solver());
    }
    Ok(())
}

#[test]
fn parallel_cones_certified_against_both_carriers() -> Result<()> {
    let pair = [
        cone(Frame::new(Point3::new(-1., 0., 0.), Vec3::Z, Vec3::X, &P)?)?,
        cone(Frame::new(Point3::new(1., 0., 0.), Vec3::Z, Vec3::X, &P)?)?,
    ];
    let chart = [-2., 0., 1.].map(|y| Point3::new(0., y, y.hypot(1.)));
    let Curve::BCurve(arc) = select_chart(pair, 1., &chart)? else {
        return Err(unsupported());
    };
    for i in 0..=16 {
        let q = arc.eval(f64::from(i) / 16.).point;
        for dx in [-1., 1.] {
            assert!(((q.x + dx).hypot(q.y) - q.z).abs() < P.solver());
        }
    }
    Ok(())
}

#[test]
fn closed_section_follows_seam_and_rejects_retracing() -> Result<()> {
    let pair = [
        plane(Point3::ORIGIN, Vec3::Z)?,
        Surface::Sphere(Sphere::new(Frame::WORLD, 1., &P)?),
    ];
    let mut chart = [7., 9., 11., 13., 15.].map(|step| {
        let (y, x) = (step * FRAC_PI_4).sin_cos();
        Point3::new(x, y, 0.)
    });
    assert!(matches!(
        select_chart(pair.clone(), 1., &chart)?,
        Curve::Circle(_)
    ));
    chart.swap(2, 3);
    assert!(select_chart(pair, 1., &chart).is_err());
    Ok(())
}

#[test]
fn shared_periodic_limit_does_not_replace_witness_checks() -> Result<()> {
    let pair = [
        plane(Point3::ORIGIN, Vec3::Z)?,
        Surface::Sphere(Sphere::new(Frame::WORLD, 1., &P)?),
    ];
    let point = |t: f64| Point3::new(t.cos(), t.sin(), 0.);
    let mut chart = [
        -P.default_local(),
        TAU * 0.25,
        TAU * 0.5,
        TAU * 0.75,
        P.default_local(),
    ]
    .map(point);
    let limits = [point(0.); 2];
    assert!(select(pair.clone(), 1., &chart, limits, &P).is_ok());
    assert!(select(pair.clone(), -1., &chart, limits, &P).is_err());
    let mut twice = chart.to_vec();
    twice.extend_from_slice(&chart[1..]);
    assert!(select(pair.clone(), 1., &twice, limits, &P).is_err());
    chart[0].z += 2. * P.linear();
    assert!(select(pair, 1., &chart, limits, &P).is_err());
    Ok(())
}

#[test]
fn oblique_torus_section_follows_order_and_rejects_root_switch() -> Result<()> {
    let torus = Torus::new(Frame::WORLD, 3., 1., &P)?;
    let plane = plane(Point3::new(0.5, 0., 0.), Vec3::X + Vec3::Z)?;
    let pair = [plane, Surface::Torus(torus)];
    let mut chart = [-1., 0., 1.].map(|t: f64| {
        let (s, c) = t.sin_cos();
        let x = 0.5 - s;
        Point3::new(x, ((3. + c).powi(2) - x * x).sqrt(), s)
    });
    let curve = select_chart(pair.clone(), 1., &chart)?;
    assert!(matches!(curve, Curve::TorusSection(_)));
    assert!(curve.eval(0.).d1.z.is_sign_positive());
    let mut flipped = pair.clone();
    flipped.swap(0, 1);
    chart.reverse();
    let curve = select_chart(flipped, 1., &chart)?;
    assert!(curve.eval(0.).d1.z.is_sign_negative());
    chart[1].y *= -1.;
    assert!(select_chart(pair, -1., &chart).is_err());
    Ok(())
}

#[test]
fn ring_torus_oval_crosses_both_turning_points() -> Result<()> {
    let torus = Torus::new(Frame::WORLD, 3., 1., &P)?;
    let pair = [
        plane(Point3::new(3., 0., 0.), Vec3::X)?,
        Surface::Torus(torus),
    ];
    let chart = [
        Point3::new(3., 7f64.sqrt(), 0.),
        Point3::new(3., 0., 1.),
        Point3::new(3., -7f64.sqrt(), 0.),
        Point3::new(3., 0., -1.),
        Point3::new(3., 7f64.sqrt(), 0.),
    ];
    let curve = select_chart(pair.clone(), 1., &chart)?;
    assert!(matches!(curve, Curve::TorusSection(_)));
    assert!(select_chart(pair, -1., &chart).is_err());
    for (i, q) in chart.iter().enumerate() {
        assert!(curve.eval(i as f64 * FRAC_PI_4 * 2.).point.distance(*q) < P.solver());
    }
    Ok(())
}

#[test]
fn malformed_and_off_carrier_chart_rejected() -> Result<()> {
    let pair = [
        plane(Point3::new(1., 0., 0.), Vec3::X)?,
        cone(Frame::WORLD)?,
    ];
    let mut chart = [-1., 0., 1.].map(|y| Point3::new(1., y, y.hypot(1.)));
    assert!(select_chart(pair.clone(), 1., &chart[..1]).is_err());
    chart[1].z += 2. * P.linear();
    assert!(select_chart(pair.clone(), 1., &chart).is_err());
    chart[1].z = f64::NAN;
    assert!(select_chart(pair, 1., &chart).is_err());
    Ok(())
}

proptest! {
    #[test]
    fn hyperbola_in_arbitrary_frames(
        azimuth in 0.0..TAU,
        tilt in 0.0..TAU,
        translation in prop::array::uniform3(-2.0..2.0),
        size in 0.01f64..2.,
        width in 0.1f64..2.,
    ) {
        let (s,c) = azimuth.sin_cos();
        let (v,w) = tilt.sin_cos();
        let [x,y,z] = translation;
        let frame = Frame::new(Point3::new(x,y,z), Vec3::new(c*v,s*v,w), Vec3::new(-s,c,0.), &P)?;
        let pair = [plane(frame.origin() + frame.x()*size, frame.x())?, cone(frame)?];
        let chart = [-width, 0., width].map(|t| frame.to_world(Vec3::new(1., t, t.hypot(1.))*size));
        let curve = select_chart(pair, 1., &chart)?;
        prop_assert!(matches!(curve, Curve::BCurve(_)));
        for i in 0..=16 {
            let point = curve.eval(f64::from(i)/16.).point;
            let q = frame.to_local(point);
            prop_assert!((q.x-size).abs() < P.solver());
            prop_assert!((q.x.hypot(q.y)-q.z).abs() < P.solver());
        }
    }
}
