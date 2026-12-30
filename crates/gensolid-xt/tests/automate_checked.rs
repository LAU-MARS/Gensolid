//! These small, original XT files exercise strict import without the viewer.
use gensolid_check::{CheckOptions, check_body};
use gensolid_core::{Precision, Result, effective_tolerance};
use gensolid_geom::{Curve, Surface};
use gensolid_math::Vec3;
use gensolid_xt::{XtImport, XtStatus, read_bytes, validity_report_bytes};

fn checked(bytes: &[u8]) -> Result<XtImport> {
    let imported = read_bytes(bytes, Precision::DEFAULT)?;
    let report = validity_report_bytes(bytes);
    assert_eq!(report.status, XtStatus::Checked);
    assert_eq!(report.decoded_bodies, 1);
    assert_eq!(imported.bodies.len(), 1);
    let checks = check_body(
        &imported.model,
        imported.bodies[0],
        &CheckOptions::default(),
    )?;
    assert!(checks.faults.is_empty());
    assert_eq!(checks.unchecked, 0);
    Ok(imported)
}

#[test]
fn finite_torus_intersection_stays_on_both_original_surfaces() -> Result<()> {
    let import = checked(include_bytes!("../../../corpus/automate-smoke/56364.x_t"))?;
    let model = &import.model;
    let g = model.geom();
    let p = Precision::DEFAULT;
    let mut found = false;
    for id in model.body_edges(import.bodies[0])? {
        let e = model.edge(id)?;
        let Some(cid) = e.curve else { continue };
        let Curve::PatchSection(c) = g.curve(cid)? else {
            continue;
        };
        let mut ring = false;
        let mut sphere = false;
        let mut surfaces = Vec::new();
        for &fin in &e.fins {
            let face = model.loop_(model.fin(fin)?.owner)?.face;
            if let Some(sid) = model.face(face)?.surface {
                sphere |= matches!(g.surface(sid)?, Surface::Sphere(_));
                ring |= matches!(g.surface(sid)?, Surface::Torus(_));
                surfaces.push(sid);
            }
        }
        if ring && sphere {
            found = true;
            let r = c.range();
            for i in 0..=64 {
                let d = c.eval(r.lo + (r.hi - r.lo) * f64::from(i) / 64.);
                assert!(d.d1.is_finite());
                for &sid in &surfaces {
                    assert!(g.project_to_surface(sid, d.point, &p)?.distance <= p.linear());
                }
            }
        }
    }
    assert!(found);
    Ok(())
}

#[test]
fn original_automate_parts_pass_after_spatial_and_trim_recovery() -> Result<()> {
    checked(include_bytes!("../../../corpus/automate-smoke/84284.x_t"))?;
    for bytes in [
        &include_bytes!("../../../corpus/automate-smoke/112508.x_t")[..],
        &include_bytes!("../../../corpus/automate-smoke/140530.x_t")[..],
    ] {
        let import = checked(bytes)?;
        let model = &import.model;
        let mut paired = 0;
        for id in model.body_edges(import.bodies[0])? {
            let edge = model.edge(id)?;
            let mut traces = 0;
            for &fin in &edge.fins {
                if model.fin_geometry(fin)?.is_some() {
                    traces += 1;
                }
            }
            if traces > 0 {
                assert_eq!(traces, 2);
                paired += 1;
            }
        }
        assert!(paired > 0);
    }
    Ok(())
}

#[test]
fn intersection_boundary_requires_one_complete_matching_position() -> Result<()> {
    let xt = include_str!("../../../corpus/automate-smoke/309195.x_t");
    let original = "41 1 196 L?.015 ";
    assert!(xt.contains(original));
    let one = xt.replacen(original, "41 1 196 B?.015 ", 1);
    let imported = checked(one.as_bytes())?;
    let model = &imported.model;
    let mut found = false;
    for edge in model.body_edges(imported.bodies[0])? {
        if let Some(cid) = model.edge(edge)?.curve {
            found |= matches!(model.geom().curve(cid)?, Curve::TorusSection(_));
        }
    }
    assert!(found);
    for invalid in ["B??", "B?.025 ", "T?.015 ", "X?.015 "] {
        let bad = xt.replacen(original, &format!("41 1 196 {invalid}"), 1);
        assert!(read_bytes(bad.as_bytes(), Precision::DEFAULT).is_err());
    }
    Ok(())
}

#[test]
fn independent_trims_keep_both_tubes_and_the_edge_direction() -> Result<()> {
    for (bytes, min_paired, rings) in [
        (
            &include_bytes!("../../../corpus/automate-smoke/351272.x_t")[..],
            1,
            0,
        ),
        (
            &include_bytes!("../../../corpus/automate-smoke/140488.x_t")[..],
            1,
            1,
        ),
        (
            &include_bytes!("../../../corpus/automate-smoke/14053.x_t")[..],
            2,
            0,
        ),
        (
            &include_bytes!("../../../corpus/automate-smoke/253078.x_t")[..],
            0,
            0,
        ),
        (
            &include_bytes!("../../../corpus/automate-smoke/337214.x_t")[..],
            1,
            0,
        ),
    ] {
        let data = checked(bytes)?;
        let model = &data.model;
        let geom = model.geom();
        let mut fins = 0;
        let mut paired = 0;
        let mut closed = 0;
        for edge in model.body_edges(data.bodies[0])? {
            let e = model.edge(edge)?;
            let Some(&first) = e.fins.first() else {
                continue;
            };
            let Some(reference) = model.fin_geometry(first)? else {
                continue;
            };
            let curve = geom.curve(e.curve.unwrap())?;
            let radius = effective_tolerance(e.tolerance, &Precision::DEFAULT);
            let r = reference.edge_range;
            if matches!(curve, Curve::PairedTrace(_)) {
                paired += 1;
                if r.periodic {
                    closed += 1;
                }
            }
            assert_eq!(e.fins.len(), 2);
            assert_ne!(model.fin(e.fins[0])?.sense, model.fin(e.fins[1])?.sense);
            for &id in &e.fins {
                let fin = model.fin_geometry(id)?.unwrap();
                assert_eq!(fin.edge_range, r);
                let face = model.loop_(model.fin(id)?.owner)?.face;
                let surface = model.face(face)?.surface.unwrap();
                let domain = fin.pcurve.range();
                for k in 0..=128 {
                    let x = f64::from(k) / 128.;
                    let q = fin
                        .pcurve
                        .eval(domain.lo + (domain.hi - domain.lo) * x)
                        .point;
                    let expected = geom.eval_surface(surface, q.x, q.y)?.point;
                    let actual = curve.eval(r.lo + (r.hi - r.lo) * x).point;
                    assert!(actual.distance(expected) <= radius);
                }
                fins += 1;
            }
        }
        assert!(fins >= 2);
        assert!(paired >= min_paired);
        assert_eq!(closed, rings);
    }
    Ok(())
}

#[test]
fn both_types_of_cylinder_cut_and_torus_cut_keep_their_carriers() -> Result<()> {
    for (bytes, torus) in [
        (
            &include_bytes!("../../../corpus/automate-smoke/182837.x_t")[..],
            false,
        ),
        (
            &include_bytes!("../../../corpus/automate-smoke/168647.x_t")[..],
            false,
        ),
        (
            &include_bytes!("../../../corpus/automate-smoke/309195.x_t")[..],
            true,
        ),
    ] {
        let data = checked(bytes)?;
        let model = &data.model;
        let mut found = false;
        for id in model.body_edges(data.bodies[0])? {
            if let Some(cid) = model.edge(id)?.curve {
                let c = model.geom().curve(cid)?;
                found |= if torus {
                    matches!(c, Curve::TorusSection(_))
                } else {
                    matches!(c, Curve::CylinderSection(_))
                };
            }
        }
        assert!(found);
    }
    Ok(())
}

#[test]
fn isolated_poles_are_reachable_and_cannot_drift_off_axis() -> Result<()> {
    for (bytes, spun) in [
        (
            &include_bytes!("../../../corpus/automate-smoke/88.x_t")[..],
            false,
        ),
        (
            &include_bytes!("../../../corpus/automate-smoke/168647.x_t")[..],
            true,
        ),
    ] {
        let mut data = checked(bytes)?;
        let model = &mut data.model;
        let body = data.bodies[0];
        let vertices = model.body_vertices(body)?;
        let mut found = false;
        for id in model.body_faces(body)? {
            if let Some(vertex) = model.face_apex(id)? {
                let face = model.face(id)?;
                assert!(!face.loops.is_empty());
                let surface = model.geom().surface(face.surface.unwrap())?;
                assert!(matches!(surface, Surface::Spun(_) | Surface::Cone(_)));
                if matches!(surface, Surface::Spun(_)) != spun {
                    continue;
                }
                assert!(vertices.contains(&vertex));
                let moved = model.vertex(vertex)?.point + Vec3::X;
                model.raw().vertex_mut(vertex)?.point = moved;
                assert!(model.face(id).is_err());
                assert!(
                    !check_body(model, body, &CheckOptions::default()).is_ok_and(|r| r.is_valid())
                );
                found = true;
                break;
            }
        }
        assert!(found);
    }
    Ok(())
}

#[test]
fn periodic_curves_and_surfaces_keep_their_periods() -> Result<()> {
    let data = checked(include_bytes!("../../../corpus/automate-smoke/154565.x_t"))?;
    let model = &data.model;
    let mut curve = false;
    for id in model.body_edges(data.bodies[0])? {
        if let Some(cid) = model.edge(id)?.curve
            && let Curve::BCurve(b) = model.geom().curve(cid)?
        {
            curve |= b.range().periodic;
        }
    }
    assert!(curve);
    let data = checked(include_bytes!("../../../corpus/automate-smoke/226086.x_t"))?;
    let model = &data.model;
    let mut patch = false;
    for id in model.body_faces(data.bodies[0])? {
        if let Some(sid) = model.face(id)?.surface
            && let Surface::BSurface(s) = model.geom().surface(sid)?
        {
            patch |= s.ranges().1.periodic;
        }
    }
    assert!(patch);
    Ok(())
}

#[test]
fn both_tolerant_fin_trims_survive_import() -> Result<()> {
    let data = checked(include_bytes!("../../../corpus/automate-smoke/365267.x_t"))?;
    let model = &data.model;
    let mut found = false;
    for id in model.body_edges(data.bodies[0])? {
        let edge = model.edge(id)?;
        if edge.fins.len() == 2
            && let Some(a) = model.fin_geometry(edge.fins[0])?
        {
            let b = model.fin_geometry(edge.fins[1])?.unwrap();
            assert_eq!(a.edge_range, b.edge_range);
            assert!(edge.curve.is_some());
            found = true;
        }
    }
    assert!(found);
    Ok(())
}

#[test]
fn both_off_axis_sphere_cuts_lie_on_the_incident_faces() -> Result<()> {
    let data = checked(include_bytes!("../../../corpus/automate-smoke/351211.x_t"))?;
    let model = &data.model;
    let precision = Precision::DEFAULT;
    let mut sections = 0;
    for id in model.body_edges(data.bodies[0])? {
        let edge = model.edge(id)?;
        let Curve::QuadricSection(section) = model.geom().curve(edge.curve.unwrap())? else {
            continue;
        };
        sections += 1;
        assert!(edge.start.is_none() && edge.end.is_none());
        assert_eq!(edge.fins.len(), 2);
        let mut cylinder = false;
        let mut sphere = false;
        for &fin in &edge.fins {
            let face = model.loop_(model.fin(fin)?.owner)?.face;
            let sid = model.face(face)?.surface.unwrap();
            let support = model.geom().surface(sid)?;
            cylinder |= matches!(support, Surface::Cylinder(_));
            sphere |= matches!(support, Surface::Sphere(_));
            for i in 0..256 {
                let t = std::f64::consts::TAU * f64::from(i) / 256.;
                let point = section.eval(t).point;
                assert!(
                    model.geom().distance_to_surface(sid, point, &precision)? <= precision.solver()
                );
            }
        }
        assert!(cylinder && sphere);
    }
    assert_eq!(sections, 2);
    Ok(())
}

#[test]
fn bounded_sections_and_spline_cuts_retain_their_carriers() -> Result<()> {
    let data = checked(include_bytes!("../../../corpus/automate-smoke/366.x_t"))?;
    let model = &data.model;
    let mut bounded = 0;
    for id in model.body_edges(data.bodies[0])? {
        let edge = model.edge(id)?;
        if let Curve::CylinderSection(c) = model.geom().curve(edge.curve.unwrap())? {
            assert!(!c.range().periodic);
            assert!(edge.start.is_some() && edge.end.is_some());
            bounded += 1;
        }
    }
    assert_eq!(bounded, 2);

    for (bytes, count) in [
        (
            &include_bytes!("../../../corpus/automate-smoke/508.x_t")[..],
            1,
        ),
        (
            &include_bytes!("../../../corpus/automate-smoke/393577.x_t")[..],
            2,
        ),
        (
            &include_bytes!("../../../corpus/automate-smoke/421460.x_t")[..],
            2,
        ),
    ] {
        let data = checked(bytes)?;
        let model = &data.model;
        let mut sections = 0;
        for id in model.body_edges(data.bodies[0])? {
            let edge = model.edge(id)?;
            if let Curve::PatchSection(_) = model.geom().curve(edge.curve.unwrap())? {
                sections += 1;
            }
        }
        assert_eq!(sections, count);
    }
    Ok(())
}

#[test]
fn rolling_ball_contacts_and_closed_surface_trace_are_native() -> Result<()> {
    let data = checked(include_bytes!("../../../corpus/automate-smoke/603.x_t"))?;
    let model = &data.model;
    let mut blends = 0;
    let mut contacts = 0;
    for face in model.body_faces(data.bodies[0])? {
        let sid = model.face(face)?.surface.unwrap();
        if matches!(model.geom().surface(sid)?, Surface::RollingBall(_)) {
            blends += 1;
        }
    }
    for id in model.body_edges(data.bodies[0])? {
        let cid = model.edge(id)?.curve.unwrap();
        if matches!(model.geom().curve(cid)?, Curve::BlendContact(_)) {
            contacts += 1;
        }
    }
    assert_eq!((blends, contacts), (1, 3));

    let data = checked(include_bytes!("../../../corpus/automate-smoke/14275.x_t"))?;
    let model = &data.model;
    let mut traces = 0;
    for id in model.body_edges(data.bodies[0])? {
        let edge = model.edge(id)?;
        if let Curve::SurfaceTrace(trace) = model.geom().curve(edge.curve.unwrap())? {
            traces += 1;
            assert!(trace.range().periodic);
            assert_eq!(edge.fins.len(), 2);
            for &fin in &edge.fins {
                assert!(model.fin_geometry(fin)?.is_some());
            }
        }
    }
    assert_eq!(traces, 1);
    Ok(())
}
