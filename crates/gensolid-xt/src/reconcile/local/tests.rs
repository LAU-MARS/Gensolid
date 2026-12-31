use super::*;
use gensolid_core::Tolerance;
use gensolid_geom::{BSurface, GeomStore, Plane, Spindle};
use gensolid_math::Point2;
use gensolid_topo::make_revolution;
use proptest::prelude::*;

// A sector of an annulus. The bottom boundary of the inner wall has
// a cubic radial perturbation with opposite lobes. The four corners
// and the other three boundaries are unchanged within solver precision.
fn sector(frame: Frame, radius: f64, angle: f64, factor: f64) -> Result<(Model, BodyId, EdgeId)> {
    let p = Precision::DEFAULT;
    let mut m = Model::new(p);
    let profile = [
        Point2::new(radius, 0.),
        Point2::new(2. * radius, 0.),
        Point2::new(2. * radius, radius),
        Point2::new(radius, radius),
    ];
    let body = make_revolution(&mut m, &profile, angle, &frame)?;
    let bottom = body.patches[0];
    let lp = m.face(bottom)?.loops[0];
    let edge = m.fin(m.loop_(lp)?.fins[0])?.edge;
    let circle = Circle::new(frame, radius, &p)?;
    let start = circle.eval(0.);
    let end = circle.eval(angle);
    let base = [
        start.point,
        start.point + start.d1 * (angle / 3.),
        end.point - end.d1 * (angle / 3.),
        end.point,
    ];
    let shift = frame.x() * (factor * p.default_local());
    let mut points = Vec::new();
    for (point, offset) in base
        .into_iter()
        .zip([Vec3::ZERO, shift, -shift, Vec3::ZERO])
    {
        points.extend([point + frame.z() * radius, point + offset]);
    }
    let wall = BSurface::new(
        3,
        1,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        vec![0., 0., 1., 1.],
        4,
        2,
        points,
        None,
    )?;
    let plane = Plane::new(Frame::new(frame.origin(), -frame.z(), frame.x(), &p)?);
    let mut raw = m.raw();
    let sid = raw.geom_mut().add_surface(Surface::Plane(plane))?;
    raw.face_mut(bottom)?.surface = Some(sid);
    let sid = raw.geom_mut().add_surface(Surface::BSurface(wall))?;
    raw.face_mut(body.patches[3])?.surface = Some(sid);
    let cid = raw.geom_mut().add_curve(Curve::Circle(circle))?;
    raw.edge_mut(edge)?.curve = Some(cid);
    Ok((m, body.body, edge))
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(12))]
    #[test]
    fn rigidly_incompatible_arc_keeps_original_and_directed_interval(
        r in 0.002_f64..0.009, angle in 0.025_f64..0.04, factor in 5.9_f64..6.4,
        x in -1.0_f64..1., y in -1.0_f64..1., z in -1.0_f64..1.
    ){
        let p = Precision::DEFAULT;
        let f = Frame::new(Point3::new(x,y,z), Vec3::new(x,y,1.), Vec3::new(1.,z,0.), &p)?;
        let (mut model, body, edge) = sector(f, r, angle, factor)?;
        let original = model.edge(edge)?.curve.ok_or_else(unresolved)?;
        let source = model.geom().curve(original)?.clone();
        let trim = span(&model,edge,original)?;
        let report = check_body(&model, body, &CheckOptions::default())?;
        prop_assert!(report.faults.iter().any(|f| f.kind == FaultKind::EdgeOffSurface));
        prop_assert!(super::super::propose(&model,edge,false).is_err());
        let fixed = try_reconcile(&mut model, &[body], &[report], &HashSet::from([edge]), |_| Ok(()))?;
        prop_assert!(fixed[0].is_valid());
        prop_assert!(check_body(&model,body,&CheckOptions::default())?.is_valid());
        prop_assert_eq!(model.geom().curve(original)?, &source);
        prop_assert!(model.edge(edge)?.tolerance.is_none());
        let id = model.edge(edge)?.curve.ok_or_else(unresolved)?;
        let new = model.geom().curve(id)?;
        prop_assert!(matches!(new, Curve::BCurve(_)));
        prop_assert_eq!(new.range(), trim);
        for k in 0..=64 {
            let t = trim.lo + (trim.hi-trim.lo)*f64::from(k)/64.;
            let (a,b) = (source.eval(t), new.eval(t));
            prop_assert!(a.point.distance(b.point) < p.default_local());
            prop_assert!(a.d1.dot(b.d1) > 0.);
        }
    }
}

#[test]
fn incompatible_tube_and_ambiguous_vertices_preserve_the_model() -> Result<()> {
    for (factor, ambiguous) in [(6., true), (8., false)] {
        let (mut m, body, edge) = sector(Frame::WORLD, 0.004, 0.03, factor)?;
        let original = m.edge(edge)?.curve;
        if ambiguous {
            let v = m.edge(edge)?.start.ok_or_else(unresolved)?;
            let end = m.edge(edge)?.end.ok_or_else(unresolved)?;
            let chord = m.vertex(v)?.point.distance(m.vertex(end)?.point);
            let ball = Tolerance::new(chord + m.precision().linear(), m.precision())?;
            m.raw().vertex_mut(v)?.tolerance = Some(ball);
        }
        let before = check_body(&m, body, &CheckOptions::default())?;
        assert!(!before.is_valid());
        let count = m.geom().curve_count();
        assert!(
            try_reconcile(
                &mut m,
                &[body],
                std::slice::from_ref(&before),
                &HashSet::from([edge]),
                |_| Ok(())
            )
            .is_err()
        );
        assert_eq!(m.geom().curve_count(), count);
        assert_eq!(m.edge(edge)?.curve, original);
        assert_eq!(check_body(&m, body, &CheckOptions::default())?, before);
    }
    Ok(())
}

#[test]
fn spans_that_reverse_or_leave_the_tube_are_rejected() -> Result<()> {
    let r = Precision::DEFAULT.default_local();
    let x = Vec3::X * r;
    let p = Point3::ORIGIN;
    let c = Curve::BCurve(BCurve::new(1, vec![0., 0., 1., 1.], vec![p, p + x], None)?);
    certify_span(&c, 0., 1., &[p, p + x * 0.25, p + x * 0.75, p + x], r)?;
    for net in [
        [p, p + x * 0.75, p + x * 0.25, p + x],
        [p, p + x * 3., p + x * 4., p + x],
    ] {
        assert!(certify_span(&c, 0., 1., &net, r).is_err());
    }
    Ok(())
}

#[test]
fn spindle_longitude_crosses_seam_but_meridian_stays_bounded() -> Result<()> {
    let p = Precision::DEFAULT;
    let mut g = GeomStore::new();
    let spindle = Spindle::new(Frame::WORLD, -0.002, 0.005, &p)?;
    let sid = g.add_surface(Surface::Spindle(spindle))?;
    let arc = ParamRange::bounded(-0.05, 0.05);
    let circle = Circle::new(Frame::WORLD, 0.003, &p)?;
    let cid = g.add_curve(Curve::Circle(circle))?;
    certify::whole(&g, cid, arc, sid, p.default_local(), &p)?;
    let wrong = Circle::new(Frame::WORLD, 0.003 + p.linear(), &p)?;
    let cid = g.add_curve(Curve::Circle(wrong))?;
    assert!(certify::whole(&g, cid, arc, sid, p.default_local(), &p).is_err());
    Ok(())
}

#[test]
fn polynomial_proof_stops_at_knots_and_rejects_rational_or_broken_sources() -> Result<()> {
    let p = Precision::DEFAULT;
    let a = Point3::ORIGIN;
    let b = a + Vec3::X;
    let c = b + Vec3::Y;
    let r = ParamRange::bounded(0., 1.);
    let rational = Curve::BCurve(BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![a, b, c],
        Some(vec![1., 2., 1.]),
    )?);
    let broken = Curve::BCurve(BCurve::new(
        1,
        vec![0., 0., 0.5, 0.5, 1., 1.],
        vec![a, b, c, c + Vec3::Z],
        None,
    )?);
    for source in [rational, broken] {
        assert!(sites(&source, r, p.default_local()).is_err());
    }
    let crease = Curve::BCurve(BCurve::new(
        1,
        vec![0., 0., 0.5, 1., 1.],
        vec![a, b, c],
        None,
    )?);
    let split = sites(&crease, r, p.default_local())?;
    assert!(split.contains(&0.5));
    let (left, right) = (jet(&crease, 0.5, 0.)?, jet(&crease, 0.5, 1.)?);
    assert!(left.1[0].contains(2.) && left.1[1].contains(0.));
    assert!(right.1[1].contains(2.) && right.1[0].contains(0.));
    Ok(())
}
