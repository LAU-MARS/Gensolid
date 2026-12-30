use super::*;
use gensolid_geom::{GeomStore, Plane};
use gensolid_topo::{FinGeometry, make_block};
use proptest::prelude::*;

fn shifted_plane(
    frame: Frame,
    size: f64,
    factor: f64,
) -> Result<(Model, BodyId, HashSet<EdgeId>, Report)> {
    let p = Precision::DEFAULT;
    let mut m = Model::new(p);
    let id = make_block(&mut m, size, 2. * size, 3. * size, &frame)?;
    let face = m.body_faces(id)?[0];
    let sid = m.face(face)?.surface.ok_or_else(unresolved)?;
    let Surface::Plane(plane) = m.geom().surface(sid)? else {
        return Err(unresolved());
    };
    let f = plane.frame();
    let shifted = Frame::new(
        f.origin() + f.z() * (factor * p.default_local()),
        f.z(),
        f.x(),
        &p,
    )?;
    let updated = m
        .raw()
        .geom_mut()
        .add_surface(Surface::Plane(Plane::new(shifted)))?;
    m.raw().face_mut(face)?.surface = Some(updated);
    let eligible = m.body_edges(id)?.into_iter().collect();
    let report = check_body(&m, id, &CheckOptions::default())?;
    Ok((m, id, eligible, report))
}

proptest! {
    #[test]
    fn preserves_source_tubes_and_validates_all_faces(
        size in 0.01_f64..3., factor in 1.05_f64..1.99,
        x in -1.0_f64..1., y in -1.0_f64..1., z in -1.0_f64..1.
    ){
        let p=Precision::DEFAULT;
        let f=Frame::new(Point3::new(x,y,z),Vec3::new(y,z,1.),Vec3::new(1.,x,0.),&p)?;
        let (mut m,body,eligible,report)=shifted_plane(f,size,factor)?;
        prop_assert!(report.faults.iter().any(|e|e.kind==FaultKind::EdgeOffSurface));
        prop_assert!(report.faults.iter().any(|e|e.kind==FaultKind::VertexOffSurface));
        let source=m.clone();
        let fixed=try_reconcile(&mut m,&[body],&[report],&eligible,|_|Ok(()))?;
        prop_assert!(fixed[0].is_valid());
        prop_assert!(check_body(&m,body,&CheckOptions::default())?.is_valid());
        for id in m.body_vertices(body)?{
            let v=m.vertex(id)?;
            let a=source.vertex(id)?;
            prop_assert_eq!(v.tolerance,a.tolerance);
            prop_assert!(v.point.distance(a.point)<=p.default_local());
        }
        for id in eligible{
            let e=m.edge(id)?;
            let old=source.edge(id)?;
            prop_assert_eq!(e.tolerance,old.tolerance);
            let cid=e.curve.ok_or_else(unresolved)?;
            let base=old.curve.ok_or_else(unresolved)?;
            prop_assert_eq!(source.geom().curve(base)?,m.geom().curve(base)?);
            let r=span(&source,id,base)?;
            for k in 0..=8{
                let t=r.lo+(r.hi-r.lo)*f64::from(k)/8.;
                let a=source.geom().eval_curve(base,t)?;
                let b=m.geom().eval_curve(cid,t)?;
                prop_assert!(a.point.distance(b.point)<p.default_local());
                prop_assert!(a.d1.dot(b.d1)>0.);
            }
        }
    }
}

#[test]
fn incompatible_support_or_failed_trim_keeps_original_geometry() -> Result<()> {
    for factor in [1.75, 2.25] {
        let (mut m, id, eligible, report) = shifted_plane(Frame::WORLD, 1., factor)?;
        let before = m.clone();
        let mut checked = false;
        let result = try_reconcile(
            &mut m,
            &[id],
            std::slice::from_ref(&report),
            &eligible,
            |_| {
                checked = true;
                Err(unresolved())
            },
        );
        assert!(result.is_err());
        assert_eq!(checked, factor < 2.);
        assert_eq!(before.geom().curve_count(), m.geom().curve_count());
        for v in m.body_vertices(id)? {
            assert_eq!(before.vertex(v)?.point, m.vertex(v)?.point);
        }
        assert_eq!(report, check_body(&m, id, &CheckOptions::default())?);
    }
    Ok(())
}

#[test]
fn refuses_a_carrier_with_transmitted_fin_geometry() -> Result<()> {
    let (mut m, id, eligible, report) = shifted_plane(Frame::WORLD, 1., 1.5)?;
    let edge = report
        .faults
        .iter()
        .find_map(|f| match f.entity {
            EntityRef::Edge(id) => Some(id),
            _ => None,
        })
        .ok_or_else(unresolved)?;
    let fid = m.edge(edge)?.fins[0];
    let pcurve = BCurve::new(
        1,
        vec![0., 0., 1., 1.],
        vec![Point3::ORIGIN, Point3::new(1., 0., 0.)],
        None,
    )?;
    m.raw().set_fin_geometry(
        fid,
        FinGeometry {
            pcurve,
            edge_range: ParamRange::bounded(0., 1.),
        },
    )?;
    let count = m.geom().curve_count();
    assert!(try_reconcile(&mut m, &[id], &[report], &eligible, |_| Ok(())).is_err());
    assert_eq!(m.geom().curve_count(), count);
    Ok(())
}

#[test]
fn an_unsampled_excursion_on_a_rational_curve_is_rejected() -> Result<()> {
    let p = Precision::DEFAULT;
    let r = p.default_local();
    let mut g = GeomStore::new();
    let sid = g.add_surface(Surface::Plane(Plane::new(Frame::WORLD)))?;
    // A short rational arch near the beginning lies wholly between two
    // proposal sites. Only a bound over the full interval can accept it.
    let a = 1. / 64.;
    let c = BCurve::new(
        2,
        vec![0., 0., 0., a, a, 1., 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(a / 2., 0., r * 6.),
            Point3::new(a, 0., 0.),
            Point3::new(0.5, 0., 0.),
            Point3::new(1., 0., 0.),
        ],
        Some(vec![1., 2., 1., 1., 1.]),
    )?;
    let cid = g.add_curve(Curve::BCurve(c))?;
    assert!(certify::whole(&g, cid, ParamRange::bounded(0., 1.), sid, r, &p).is_err());
    Ok(())
}

#[test]
fn short_directed_trim_cannot_become_its_complement() -> Result<()> {
    let period = std::f64::consts::TAU;
    let arc = ParamRange::bounded(period - 0.1, period + 0.1);
    assert!(
        check_direction(
            arc,
            ParamRange::bounded(0.1, period - 0.1),
            ParamRange::FULL_TURN
        )
        .is_err()
    );
    check_direction(arc, ParamRange::bounded(-0.1, 0.1), ParamRange::FULL_TURN)
}

#[test]
fn opposite_offsets_require_distinct_bounded_pole_displacements() -> Result<()> {
    let p = Precision::DEFAULT;
    let mut m = Model::new(p);
    let body = make_block(&mut m, 1., 2., 3., &Frame::WORLD)?;
    let id = m.body_edges(body)?[0];
    let e = m.edge(id)?;
    let a = m.vertex(e.start.ok_or_else(unresolved)?)?.point;
    let b = m.vertex(e.end.ok_or_else(unresolved)?)?.point;
    let Surface::Plane(plane) = m.geom().surface(supports(&m, id)?[0])? else {
        return Err(unresolved());
    };
    let dz = plane.frame().z() * (1.5 * p.default_local());
    let curve = BCurve::new(
        1,
        vec![0., 0., 0.25, 0.75, 1., 1.],
        vec![a, a + (b - a) * 0.25 + dz, a + (b - a) * 0.75 - dz, b],
        Some(vec![1., 1., 1., 1.]),
    )?;
    let cid = m.raw().geom_mut().add_curve(Curve::BCurve(curve.clone()))?;
    m.raw().edge_mut(id)?.curve = Some(cid);
    let report = check_body(&m, body, &CheckOptions::default())?;
    assert!(!report.is_valid());
    assert!(propose(&m, id, false).is_err());
    let fixed = try_reconcile(&mut m, &[body], &[report], &HashSet::from([id]), |_| Ok(()))?;
    assert!(fixed[0].is_valid());
    let Curve::BCurve(new) = m.geom().curve(m.edge(id)?.curve.ok_or_else(unresolved)?)? else {
        return Err(unresolved());
    };
    assert_eq!(new.degree(), curve.degree());
    assert_eq!(new.knots(), curve.knots());
    assert_eq!(new.weights(), curve.weights());
    for (before, after) in curve.points().iter().zip(new.points()) {
        assert!(before.distance(*after) < p.default_local());
    }
    Ok(())
}

#[test]
fn pole_motion_inside_the_tube_cannot_flip_or_collapse_a_span() -> Result<()> {
    let r = Precision::DEFAULT.default_local();
    let a = BCurve::new(
        1,
        vec![0., 0., 1., 1.],
        vec![Point3::ORIGIN, Point3::new(r * 0.25, 0., 0.)],
        None,
    )?;
    for x in [0., -r * 0.25] {
        let b = adjust::within_tube(&a, vec![Point3::ORIGIN, Point3::new(x, 0., 0.)], r)?;
        assert!(adjust::orientation(&a, &b).is_err());
    }
    Ok(())
}

#[test]
fn rounded_translation_cannot_erase_a_short_knot_span() -> Result<()> {
    let p = Precision::DEFAULT;
    let r = p.default_local();
    let shift = Vec3::X * (r * 0.5);
    let tiny = r * f64::EPSILON * f64::EPSILON;
    let a = BCurve::new(
        1,
        vec![0., 0., 0.5, 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(tiny, 0., 0.),
            Point3::new(1., 0., 0.),
        ],
        None,
    )?;
    let range = a.range();
    assert!(translated(&Curve::BCurve(a), shift, range, r, &p).is_err());
    Ok(())
}

#[test]
fn changed_interval_on_an_incident_pcurve_is_rejected() -> Result<()> {
    let p = Precision::DEFAULT;
    let mut model = Model::new(p);
    let body = make_block(&mut model, 1., 1., 1., &Frame::WORLD)?;
    let edge = model.body_edges(body)?[0];
    let e = model.edge(edge)?;
    let fin = e.fins[0];
    let anchor = e.start.ok_or_else(unresolved)?;
    let before = span(&model, edge, e.curve.ok_or_else(unresolved)?)?;
    let pcurve = BCurve::new(
        1,
        vec![0., 0., 1., 1.],
        vec![Point3::ORIGIN, Point3::new(1., 0., 0.)],
        None,
    )?;
    model.raw().set_fin_geometry(
        fin,
        FinGeometry {
            pcurve,
            edge_range: before,
        },
    )?;
    check_incident(&model, edge, before)?;
    assert!(vertices(&model, &[body], &BTreeSet::from([anchor])).is_err());
    let different = ParamRange::bounded(before.lo + p.default_local(), before.hi);
    assert!(check_incident(&model, edge, different).is_err());
    Ok(())
}

#[test]
fn translated_conics_and_weighted_spline_keep_their_carrier_and_tube() -> Result<()> {
    let p = Precision::DEFAULT;
    let r = p.default_local();
    let shift = Vec3::Z * (r * 0.75);
    let mut g = GeomStore::new();
    let plane = g.add_surface(Surface::Plane(Plane::new(Frame::WORLD)))?;
    let frame = Frame::new(Point3::ORIGIN - shift, Vec3::Z, Vec3::X, &p)?;
    let cylinder = g.add_surface(Surface::Cylinder(gensolid_geom::Cylinder::new(
        Frame::WORLD,
        0.01,
        &p,
    )?))?;
    let spline = BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![
            Point3::ORIGIN - shift,
            Point3::new(0.01, 0., 0.) - shift,
            Point3::new(0.02, 0.01, 0.) - shift,
        ],
        Some(vec![1., 2., 1.]),
    )?;
    for a in [
        Curve::Circle(Circle::new(frame, 0.01, &p)?),
        Curve::Ellipse(Ellipse::new(frame, 0.01, 0.005, &p)?),
        Curve::BCurve(spline),
    ] {
        let span = a.range();
        let b = translated(&a, shift, span, r, &p)?;
        assert_eq!(std::mem::discriminant(&a), std::mem::discriminant(&b));
        for i in 0..=16 {
            let t = span.lo + f64::from(i) * (span.hi - span.lo) / 16.;
            let (q, w) = (a.eval(t), b.eval(t));
            assert!(q.point.distance(w.point) < r);
            assert!(q.d1.dot(w.d1) > 0.);
        }
        let cid = g.add_curve(b)?;
        certify::whole(&g, cid, span, plane, r, &p)?;
        if matches!(a, Curve::Circle(_)) {
            certify::whole(&g, cid, span, cylinder, r, &p)?;
        }
    }
    Ok(())
}
