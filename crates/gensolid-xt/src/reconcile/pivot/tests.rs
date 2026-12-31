use super::*;
use gensolid_geom::{GeomStore, Plane, Spun};
use gensolid_math::Point2;
use gensolid_topo::make_revolution;
use proptest::prelude::*;
use std::f64::consts::{FRAC_PI_2, TAU};

// A quarter annulus with a tilted circular edge. Its two ends depart
// from the bottom plane on opposite sides, too far for a translation.
// Use a spun linear spline for the inner wall, extending in both
// directions so the trim can cross the zero-angle seam.
fn annulus(frame: Frame, radius: f64, factor: f64) -> Result<(Model, BodyId, EdgeId)> {
    let p = Precision::DEFAULT;
    let mut model = Model::new(p);
    let profile = [
        Point2::new(radius, 0.),
        Point2::new(2. * radius, 0.),
        Point2::new(2. * radius, radius),
        Point2::new(radius, radius),
    ];
    let body = make_revolution(&mut model, &profile, FRAC_PI_2, &frame)?;
    let bottom = body.patches[0];
    let lp = model.face(bottom)?.loops[0];
    let id = model.fin(model.loop_(lp)?.fins[0])?.edge;
    let (o, x, y, z) = (frame.origin(), frame.x(), frame.y(), frame.z());
    let mut raw = model.raw();
    let plane = raw
        .geom_mut()
        .add_surface(Surface::Plane(Plane::new(Frame::new(o, -z, x, &p)?)))?;
    raw.face_mut(bottom)?.surface = Some(plane);
    let line = BCurve::new(
        1,
        vec![0., 0., 1., 1.],
        vec![o + (x - z) * radius, o + (x + z) * radius],
        None,
    )?;
    let generator = raw.geom_mut().add_curve(Curve::BCurve(line))?;
    let wall = raw
        .geom_mut()
        .add_surface(Surface::Spun(Spun::new(generator, o, z, &p)?))?;
    raw.face_mut(body.patches[3])?.surface = Some(wall);
    let tilt = factor * p.default_local() / radius;
    let f = Frame::new(o, z + (x - y) * tilt, x, &p)?;
    let cid = raw
        .geom_mut()
        .add_curve(Curve::Circle(Circle::new(f, radius, &p)?))?;
    raw.edge_mut(id)?.curve = Some(cid);
    Ok((model, body.body, id))
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(12))]
    #[test]
    fn opposite_errors_on_a_tilted_circle_keep_the_arc_and_both_tubes(
        radius in 0.002_f64..0.025, factor in 1.87_f64..1.99,
        x in -1.0_f64..1., y in -1.0_f64..1., z in -1.0_f64..1.,
    ) {
        let p = Precision::DEFAULT;
        let f = Frame::new(Point3::new(x, y, z), Vec3::new(x, y, 1.), Vec3::new(1., z, 0.), &p)?;
        let (mut m, body, id) = annulus(f, radius, factor)?;
        let before = m.edge(id)?.curve.ok_or_else(unresolved)?;
        let source = m.geom().curve(before)?.clone();
        let trim = span(&m, id, before)?;
        let report = check_body(&m, body, &CheckOptions::default())?;
        prop_assert!(report.faults.iter().any(|f| f.kind == FaultKind::EdgeOffSurface));
        let result = try_reconcile(&mut m, &[body], &[report], &HashSet::from([id]), |_| Ok(()))?;
        prop_assert!(result[0].is_valid());
        prop_assert!(check_body(&m, body, &CheckOptions::default())?.is_valid());
        prop_assert_eq!(m.geom().curve(before)?, &source);
        prop_assert!(m.edge(id)?.tolerance.is_none());
        let after = m.edge(id)?.curve.ok_or_else(unresolved)?;
        let corrected = m.geom().curve(after)?;
        let Curve::Circle(c) = corrected else {return Err(TestCaseError::fail("changed circle type"));};
        prop_assert_eq!(c.radius().to_bits(), radius.to_bits());
        for i in 0..=32 {
            let t = trim.lo + (trim.hi - trim.lo) * f64::from(i) / 32.;
            let (a, b) = (source.eval(t), corrected.eval(t));
            prop_assert!(a.point.distance(b.point) < p.default_local());
            prop_assert!(a.d1.dot(b.d1) > 0.);
        }
    }
}

#[test]
fn failed_trim_rolls_back_a_pivot() -> Result<()> {
    let (mut m, body, id) = annulus(Frame::WORLD, 0.01, 1.9)?;
    let report = check_body(&m, body, &CheckOptions::default())?;
    let before = m.edge(id)?.curve;
    let count = m.geom().curve_count();
    let mut reached = false;
    let outcome = try_reconcile(
        &mut m,
        &[body],
        std::slice::from_ref(&report),
        &HashSet::from([id]),
        |_| {
            reached = true;
            Err(unresolved())
        },
    );
    assert!(reached && outcome.is_err());
    assert_eq!(before, m.edge(id)?.curve);
    assert_eq!(count, m.geom().curve_count());
    assert_eq!(report, check_body(&m, body, &CheckOptions::default())?);
    Ok(())
}

#[test]
fn matching_ends_do_not_certify_an_interior_excursion_or_reversal() -> Result<()> {
    let p = Precision::DEFAULT;
    let radius = 0.01;
    let tolerance = p.default_local();
    let original = Curve::Ellipse(Ellipse::new(Frame::WORLD, radius, radius / 2., &p)?);
    let tilt = 3. * tolerance / radius;
    let tipped = Frame::new(Point3::ORIGIN, Vec3::Z + Vec3::Y * tilt, Vec3::X, &p)?;
    let opposite = Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::X, &p)?;
    for f in [tipped, opposite] {
        let candidate = Curve::Ellipse(Ellipse::new(f, radius, radius / 2., &p)?);
        assert!(check(&original, &candidate, ParamRange::FULL_TURN, tolerance).is_err());
    }
    let small = ParamRange::bounded(TAU - 0.1, TAU + 0.1);
    let arc = Curve::Ellipse(Ellipse::new(tipped, radius, radius / 2., &p)?);
    check(&original, &arc, small, tolerance)
}

#[test]
fn spun_wall_refuses_a_concentric_edge_outside_its_tube() -> Result<()> {
    let p = Precision::DEFAULT;
    let r = 0.01;
    let mut g = GeomStore::new();
    let profile = g.add_curve(Curve::BCurve(BCurve::new(
        1,
        vec![0., 0., 1., 1.],
        vec![Point3::new(r, 0., -r), Point3::new(r, 0., r)],
        None,
    )?))?;
    let sid = g.add_surface(Surface::Spun(Spun::new(
        profile,
        Point3::ORIGIN,
        Vec3::Z,
        &p,
    )?))?;
    let cid = g.add_curve(Curve::Circle(Circle::new(
        Frame::WORLD,
        r + p.linear(),
        &p,
    )?))?;
    assert!(certify::whole(&g, cid, ParamRange::FULL_TURN, sid, p.default_local(), &p).is_err());
    Ok(())
}
