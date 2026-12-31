use super::*;
use gensolid_geom::Plane;
use gensolid_topo::make_block;
use proptest::prelude::*;

// Tilt one face of a cube about a line parallel to two of its sides.
// At the two ends of the other sides the signed errors have opposite signs.
fn tilted_face(
    frame: Frame,
    size: f64,
    factor: f64,
    offset: f64,
) -> Result<(Model, BodyId, EdgeId)> {
    let p = Precision::DEFAULT;
    let mut model = Model::new(p);
    let body = make_block(&mut model, size, size, size, &frame)?;
    let id = model.body_edges(body)?[0];
    let edge = model.edge(id)?;
    let a = model.vertex(edge.start.ok_or_else(unresolved)?)?.point;
    let b = model.vertex(edge.end.ok_or_else(unresolved)?)?.point;
    let face = model.loop_(model.fin(edge.fins[0])?.owner)?.face;
    let surface = model.face(face)?.surface.ok_or_else(unresolved)?;
    let Surface::Plane(plane) = model.geom().surface(surface)? else {
        return Err(unresolved());
    };
    let z = plane.frame().z();
    let radius = p.default_local();
    let x = (b - a) / size;
    let origin = a + (b - a) * 0.5 + z * (offset * radius);
    let tilted = Frame::new(origin, z + x * (2. * factor * radius / size), x, &p)?;
    let sid = model
        .raw()
        .geom_mut()
        .add_surface(Surface::Plane(Plane::new(tilted)))?;
    model.raw().face_mut(face)?.surface = Some(sid);
    Ok((model, body, id))
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]
    #[test]
    fn opposite_end_errors_preserve_all_directed_edges_and_vertex_balls(
        size in 0.005_f64..2., factor in 1.55_f64..1.74,
        x in -1.0_f64..1., y in -1.0_f64..1., z in -1.0_f64..1.
    ) {
        let p = Precision::DEFAULT;
        let frame = Frame::new(Point3::new(x, y, z), Vec3::new(x, y, 1.), Vec3::new(1., z, 0.), &p)?;
        let (mut m, body, edge) = tilted_face(frame, size, factor, 0.25)?;
        let original = m.clone();
        let report = check_body(&m, body, &CheckOptions::default())?;
        prop_assert!(report.faults.iter().any(|f| f.entity == EntityRef::Edge(edge)));
        prop_assert!(report.faults.iter().any(|f| f.kind == FaultKind::VertexOffSurface));
        prop_assert!(super::super::propose(&m, edge, false).is_err());
        let eligible = m.body_edges(body)?.into_iter().collect();
        let fixed = try_reconcile(&mut m, &[body], &[report], &eligible, |_| Ok(()))?;
        prop_assert!(fixed[0].is_valid());
        prop_assert!(check_body(&m, body, &CheckOptions::default())?.is_valid());
        for id in m.body_vertices(body)? {
            let (a, b) = (original.vertex(id)?, m.vertex(id)?);
            prop_assert_eq!(a.tolerance, b.tolerance);
            prop_assert!(a.point.distance(b.point) < p.default_local());
        }
        for id in eligible {
            let (a, b) = (original.edge(id)?, m.edge(id)?);
            prop_assert_eq!(a.tolerance, b.tolerance);
            let ca = a.curve.ok_or_else(unresolved)?;
            let cb = b.curve.ok_or_else(unresolved)?;
            prop_assert_eq!(original.geom().curve(ca)?, m.geom().curve(ca)?);
            let before = span(&original, id, ca)?;
            let after = span(&m, id, cb)?;
            check_direction(before, after, m.geom().curve_range(cb)?)?;
            let (Curve::Line(u), Curve::Line(v)) = (m.geom().curve(ca)?, m.geom().curve(cb)?) else {
                return Err(TestCaseError::fail("expected two straight lines"));
            };
            check_line(u, v, before, p.default_local())?;
            check_line(u, v, after, p.default_local())?;
            for sid in supports(&m, id)? {
                certify::whole(m.geom(), cb, after, sid, p.default_local(), &p)?;
            }
        }
    }
}

#[test]
fn incident_end_with_valid_interior_requires_an_eligible_carrier() -> Result<()> {
    let (m, body, id) = tilted_face(Frame::WORLD, 1., 1.5, 0.)?;
    let report = check_body(&m, body, &CheckOptions::default())?;
    assert!(
        !report
            .faults
            .iter()
            .any(|f| f.entity == EntityRef::Edge(id))
    );
    assert!(
        report
            .faults
            .iter()
            .any(|f| f.kind == FaultKind::VertexOffSurface)
    );
    let r = span(&m, id, m.edge(id)?.curve.ok_or_else(unresolved)?)?;
    let mut selected = BTreeSet::new();
    assert!(include_incident(&m, &mut selected, &[(id, r)], &HashSet::new()).is_err());
    include_incident(&m, &mut selected, &[(id, r)], &HashSet::from([id]))?;
    assert!(selected.contains(&id));
    Ok(())
}

#[test]
fn failed_trim_rolls_back_both_tilted_lines_and_vertices() -> Result<()> {
    let (mut m, body, edge) = tilted_face(Frame::WORLD, 1., 1.625, 0.25)?;
    let before = m.clone();
    let eligible = m.body_edges(body)?.into_iter().collect();
    let report = check_body(&m, body, &CheckOptions::default())?;
    let mut reached = false;
    let result = try_reconcile(
        &mut m,
        &[body],
        std::slice::from_ref(&report),
        &eligible,
        |candidate| {
            assert_ne!(candidate.edge(edge)?.curve, before.edge(edge)?.curve);
            reached = true;
            Err(unresolved())
        },
    );
    assert!(reached && result.is_err());
    assert_eq!(m.geom().curve_count(), before.geom().curve_count());
    for v in m.body_vertices(body)? {
        assert_eq!(m.vertex(v)?.point, before.vertex(v)?.point);
    }
    for id in eligible {
        assert_eq!(m.edge(id)?.curve, before.edge(id)?.curve);
    }
    assert_eq!(check_body(&m, body, &CheckOptions::default())?, report);
    Ok(())
}

#[test]
fn refuses_reversed_direction_or_an_escape_at_the_exposed_tip() -> Result<()> {
    let p = Precision::DEFAULT;
    let radius = p.default_local();
    let base = Line::new(Point3::ORIGIN, Vec3::X, &p)?;
    let reverse = Line::new(Point3::ORIGIN, -Vec3::X, &p)?;
    let small = ParamRange::bounded(0., radius * 0.25);
    assert!(check_line(&base, &reverse, small, radius).is_err());
    let tilt = Line::new(Point3::ORIGIN, Vec3::X + Vec3::Y * (radius * 0.875), &p)?;
    check_line(&base, &tilt, ParamRange::bounded(0., 1.), radius)?;
    assert!(check_line(&base, &tilt, ParamRange::bounded(0., 1.25), radius).is_err());
    Ok(())
}
