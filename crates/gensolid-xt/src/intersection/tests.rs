use super::*;
use gensolid_geom::{Cone, Plane, Sphere, Torus};
use proptest::prelude::*;
use std::f64::consts::{FRAC_PI_4, TAU};

const P: Precision = Precision::DEFAULT;

fn bilinear(point: impl Fn(f64, f64) -> Point3) -> Result<gensolid_geom::BSurface> {
    gensolid_geom::BSurface::new(
        1,
        1,
        vec![0., 0., 1., 1.],
        vec![0., 0., 1., 1.],
        2,
        2,
        vec![point(0., 0.), point(0., 1.), point(1., 0.), point(1., 1.)],
        None,
    )
}

#[test]
fn directed_spline_pair_requires_both_supports_and_ordered_chart() -> Result<()> {
    let a = bilinear(|u, v| Point3::new(u, v, 0.))?;
    let b = bilinear(|u, v| Point3::new(u, 0.5, v - 0.5))?;
    let pair = [Surface::BSurface(a), Surface::BSurface(b)];
    let mut chart = [0.25, 0.5, 0.75].map(|u| Point3::new(u, 0.5, 0.));
    let c = select_chart(pair.clone(), 1., &chart)?;
    assert!(matches!(c, Curve::PatchSection(_)));
    assert!(c.eval(0.5).point.distance(chart[1]) < P.solver());
    assert!(select_chart(pair.clone(), -1., &chart).is_err());
    chart[1].y += P.linear() * 2.;
    assert!(select_chart(pair, 1., &chart).is_err());
    Ok(())
}

#[test]
fn continued_chart_still_requires_an_actual_on_surface_branch() -> Result<()> {
    let a = bilinear(|u, v| Point3::new(u, v, 0.))?;
    let cut = plane(Point3::new(0., 0.5, 0.), Vec3::Y)?;
    let mut chart = [-0.125, 0.25, 0.75].map(|u| Point3::new(u, 0.5, 0.));
    let ends = [chart[0], chart[2]];
    assert!(patch::resolve(&a, &cut, false, &chart, ends, &P).is_err());
    let extended = patch::continue_chart(&a, &chart, ends, &P)?;
    assert!(patch::local_extension(&a, &extended));
    assert!(!patch::local_extension(
        &a,
        &extended.continued(true, -1., &P)?
    ));
    let outside = [Point3::new(-0.125, 0.5, 0.), Point3::new(-0.25, 0.5, 0.)];
    assert!(patch::continue_chart(&a, &outside, outside, &P).is_err());
    let c = patch::resolve(&extended, &cut, false, &chart, ends, &P)?;
    assert!(c.eval(c.range().lo).point.distance(ends[0]) < P.solver());
    chart[1].z += 2. * P.linear();
    assert!(patch::resolve(&extended, &cut, false, &chart, ends, &P).is_err());
    Ok(())
}

#[test]
fn terminating_saddle_keeps_the_incident_branch_and_true_tip() -> Result<()> {
    let saddle = bilinear(|u, v| Point3::new(u, 2. * v - 1., u * (2. * v - 1.)))?;
    let cut = plane(Point3::ORIGIN, Vec3::Z)?;
    let chart = [0.125, 0.5, 1.].map(|x| Point3::new(x, 0., 0.));
    let ends = [Point3::ORIGIN, chart[2]];
    let c = patch::resolve(&saddle, &cut, false, &chart, ends, &P)?;
    assert!(c.eval(c.range().lo).point.distance(ends[0]) < P.linear());
    assert!(c.eval(0.5).d1.x.is_sign_positive());
    assert!(patch::resolve(&saddle, &cut, true, &chart, ends, &P).is_err());
    let fake = [Point3::new(0.0625, 0., 0.), chart[2]];
    assert!(patch::resolve(&saddle, &cut, false, &chart, fake, &P).is_err());
    Ok(())
}

#[test]
fn transverse_ring_pair_uses_the_oriented_common_circle() -> Result<()> {
    let ring = |z| -> Result<Surface> {
        let f = Frame::from_axis(Point3::new(0., 0., z), Vec3::Z, &P)?;
        Ok(Surface::Torus(Torus::new(f, 3., 1., &P)?))
    };
    let pair = [ring(-0.5)?, ring(0.5)?];
    let radius = 3. + 3_f64.sqrt() * 0.5;
    let chart =
        [-0.125_f64, 0., 0.125].map(|a| Point3::new(radius * a.cos(), radius * a.sin(), 0.));
    let curve = select_chart(pair.clone(), 1., &chart)?;
    let r = curve.range();
    for i in 0..=16 {
        let q = curve.eval(r.lo + (r.hi - r.lo) * f64::from(i) / 16.);
        assert!(q.point.z.abs() < P.solver());
        assert!((q.point.x.hypot(q.point.y) - radius).abs() < P.solver());
        assert!(q.d1.y.is_sign_positive());
    }
    assert!(select_chart(pair, -1., &chart).is_err());
    Ok(())
}

#[test]
fn spindle_pair_solves_both_positive_radial_sheets() -> Result<()> {
    let spindle = |z| -> Result<Surface> {
        let f = Frame::from_axis(Point3::new(0., 0., z), Vec3::Z, &P)?;
        Ok(Surface::Spindle(gensolid_geom::Spindle::new(
            f, 0.5, 1., &P,
        )?))
    };
    let pair = [spindle(-0.5)?, spindle(0.5)?];
    let radius = 0.5 + 3_f64.sqrt() * 0.5;
    let chart =
        [-0.03125_f64, 0., 0.03125].map(|a| Point3::new(radius * a.cos(), radius * a.sin(), 0.));
    let curve = select_chart(pair, 1., &chart)?;
    let r = curve.range();
    for i in 0..=16 {
        let q = curve.eval(r.lo + (r.hi - r.lo) * f64::from(i) / 16.);
        assert!(q.point.z.abs() < P.solver());
        assert!((q.point.x.hypot(q.point.y) - radius).abs() < P.solver());
        assert!(q.d1.y.is_sign_positive());
    }
    Ok(())
}

#[test]
fn finite_spindle_section_selects_height_and_orientation() -> Result<()> {
    let spindle = gensolid_geom::Spindle::new(Frame::WORLD, 0.5, 1., &P)?;
    let cylinder = gensolid_geom::Cylinder::new(Frame::WORLD, 1., &P)?;
    let pair = [Surface::Spindle(spindle), Surface::Cylinder(cylinder)];
    let chart = [-0.6, -0.3, 0., 0.3, 0.6].map(|u| spindle.eval(u, TAU / 6.).point);
    let curve = select_chart(pair.clone(), 1., &chart)?;
    let range = curve.range();
    for i in 0..=16 {
        let d = curve.eval(range.lo + (range.hi - range.lo) * f64::from(i) / 16.);
        assert!((d.point.z - 3_f64.sqrt() * 0.5).abs() < P.solver());
        assert!((d.point.x.hypot(d.point.y) - 1.).abs() < P.solver());
        assert!(d.d1.y.is_sign_positive());
    }
    assert!(select_chart(pair.clone(), -1., &chart).is_err());
    let mut wrong = chart;
    wrong[2].z = -wrong[2].z;
    assert!(select_chart(pair, 1., &wrong).is_err());
    Ok(())
}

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
fn parallel_spindle_oval_checks_both_turns_and_surface_order() -> Result<()> {
    let spindle = Surface::Spindle(gensolid_geom::Spindle::new(Frame::WORLD, 1., 3., &P)?);
    let frame = Frame::from_axis(Point3::new(5., 0., 0.), Vec3::Z, &P)?;
    let cylinder = Surface::Cylinder(gensolid_geom::Cylinder::new(frame, 4., &P)?);
    // At the two turns rho=4. In the middle rho=1, on the far
    // side of the spurious inner root rho=2 of the squared equation.
    let half = (5_f64 / 8.).acos();
    let chart = [-1_f64, -0.5, 0., 0.5, 1.].map(|k| {
        let (s, c) = (std::f64::consts::PI + k * half).sin_cos();
        let (x, y) = (5. + 4. * c, 4. * s);
        let rho = x.hypot(y);
        let z = ((4. - rho) * (rho + 2.)).max(0.).sqrt();
        Point3::new(x, y, if k.abs() >= 1. { 0. } else { z })
    });
    for (pair, sense) in [
        ([spindle.clone(), cylinder.clone()], 1.),
        ([cylinder, spindle], -1.),
    ] {
        let curve = select_chart(pair.clone(), sense, &chart)?;
        assert!(matches!(curve, Curve::QuadricSection(_)));
        assert!(select_chart(pair, -sense, &chart).is_err());
    }
    Ok(())
}

#[test]
fn parallel_spindle_full_turn_cannot_switch_height_branches() -> Result<()> {
    let spindle = Surface::Spindle(gensolid_geom::Spindle::new(Frame::WORLD, 0.5, 1.5, &P)?);
    let frame = Frame::from_axis(Point3::new(1., 0., 0.), -Vec3::Z, &P)?;
    let cylinder = Surface::Cylinder(gensolid_geom::Cylinder::new(frame, 0.75, &P)?);
    let pair = [spindle, cylinder];
    let mut chart = std::array::from_fn::<_, 9, _>(|j| {
        let (s, c) = ((j % 8) as f64 * FRAC_PI_4).sin_cos();
        let (x, y) = (1. + 0.75 * c, 0.75 * s);
        let rho = x.hypot(y);
        Point3::new(x, y, ((2. - rho) * (rho + 1.)).sqrt())
    });
    assert!(matches!(
        select_chart(pair.clone(), 1., &chart)?,
        Curve::QuadricSection(_)
    ));
    chart[4].z = -chart[4].z;
    assert!(select_chart(pair, 1., &chart).is_err());
    Ok(())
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
