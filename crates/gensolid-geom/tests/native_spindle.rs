//! The XT meridian is bounded, and its parameter is an angle, not a
//! rational conic parameter. Check both sheets and the actual turning points.
use gensolid_core::{Precision, Result};
use gensolid_geom::{
    BCurve, ConicArc, Curve, Ellipse, GeomStore, Line, Plane, Spindle, Surface, SurfaceTrace,
    TorusSection,
};
use gensolid_math::{Frame, Point3, Vec3};
use proptest::prelude::*;
use std::f64::consts::TAU;

const P: Precision = Precision::DEFAULT;

#[test]
fn quartic_graph_rejects_retracing_between_regular_cells() -> Result<()> {
    use gensolid_geom::{BSurface, PatchSection, Torus};
    let ring = Surface::Torus(Torus::new(Frame::WORLD, 3., 1., &P)?);
    let poles = [3., 3.2, 3.1, 3.4]
        .into_iter()
        .flat_map(|x| [Point3::new(x, 0., 0.85), Point3::new(x, 0., 1.05)])
        .collect();
    let folded = BSurface::new(
        1,
        1,
        vec![0., 0., 1. / 3., 2. / 3., 1., 1.],
        vec![0., 0., 1., 1.],
        4,
        2,
        poles,
        None,
    )?;
    let ends = [[0., 0.75], [1., (0.84_f64.sqrt() - 0.85) / 0.2]];
    assert!(PatchSection::new(&folded, &ring, &ends, &P).is_err());
    Ok(())
}

#[test]
fn quartic_graph_stays_on_the_outer_ring_between_witnesses() -> Result<()> {
    use gensolid_geom::{BSurface, PatchSection, Torus};
    let ring = Surface::Torus(Torus::new(Frame::WORLD, 3., 1., &P)?);
    let rectangle = |z| {
        BSurface::new(
            1,
            1,
            vec![0., 0., 1., 1.],
            vec![0., 0., 1., 1.],
            2,
            2,
            vec![
                Point3::new(3.5, -1., z),
                Point3::new(4.5, -1., z),
                Point3::new(3.5, 1., z),
                Point3::new(4.5, 1., z),
            ],
            None,
        )
    };
    let x = 15_f64.sqrt() - 3.5;
    let ends = [[0., x], [1., x]];
    let cut = PatchSection::new(&rectangle(0.)?, &ring, &ends, &P)?;
    for i in 0..=32 {
        let d = cut.eval(f64::from(i) / 32.);
        assert!((d.point.x.hypot(d.point.y) - 4.).abs() < P.solver());
        assert!(d.point.to_vec().dot(d.d1).abs() < P.solver());
    }
    assert!(PatchSection::new(&rectangle(1.)?, &ring, &ends, &P).is_err());
    Ok(())
}

fn segment(a: Point3, b: Point3) -> Result<BCurve> {
    BCurve::new(1, vec![0., 0., 1., 1.], vec![a, b], None)
}

#[test]
fn spun_arc_keeps_the_transmitted_angles_and_the_poles() -> Result<()> {
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X, &P)?;
    let e = Ellipse::new(frame, 3., 2., &P)?;
    let cap = TAU * 0.25;
    assert!(ConicArc::new(e, [cap, -cap], &P).is_err());
    assert!(ConicArc::new(e, [0., P.angular() * 0.5], &P).is_err());
    let arc = Curve::ConicArc(ConicArc::new(e, [-cap, cap], &P)?);
    let trace = |last| {
        let uv = segment(Point3::new(-cap, 0., 0.), Point3::new(last, TAU, 0.))?;
        SurfaceTrace::spun(&arc, Point3::ORIGIN, Vec3::Z, uv, &P)
    };
    assert!(trace(cap + P.angular()).is_err());
    let lifted = trace(cap)?;
    for t in [0., 0.125, 0.375, 0.5, 0.75, 1.] {
        let (s, c) = (t * TAU).sin_cos();
        let (a, b) = ((2. * t - 1.) * cap).sin_cos();
        let expected = Point3::new(3. * b * c, 3. * b * s, 2. * a);
        assert!(lifted.eval(t).point.distance(expected) < P.solver());
    }
    Ok(())
}

#[test]
fn invalid_sheets_pole_crossings_and_outside_trims_are_rejected() -> Result<()> {
    for major in [-1., -1. + P.degenerate_length() * 0.25, 0., 2., f64::NAN] {
        assert!(Spindle::new(Frame::WORLD, major, 1., &P).is_err());
    }
    let plane = Plane::new(Frame::from_axis(Point3::ORIGIN, Vec3::X, &P)?);
    for major in [-0.5, 0.5, 1.] {
        let s = Spindle::new(Frame::WORLD, major, 1., &P)?;
        let end = s.meridian_range().hi;
        assert!(s.eval(0., end).point.x.abs() < P.solver());
        let seed = Point3::new(0., major + 1., 0.);
        assert!(TorusSection::spindle(plane, s, seed, false, &P).is_err());
        let uv = segment(Point3::ORIGIN, Point3::new(1., end + P.angular(), 0.))?;
        assert!(SurfaceTrace::new(&Surface::Spindle(s), uv).is_err());
    }
    Ok(())
}

proptest! {
    #[test]
    fn oblique_sections_turn_regularly_on_the_selected_sheet(
        scale in 0.01f64..2.,
        translation in prop::array::uniform3(-1.0..1.0),
        azimuth in 0.0..TAU,
        tilt in 0.0..TAU,
        slope in -0.1f64..0.1,
        k in 0.35f64..0.75,
        t in -TAU..TAU,
        reverse in any::<bool>(),
    ) {
        let [x,y,z] = translation;
        let (s,c) = azimuth.sin_cos();
        let (a,b) = tilt.sin_cos();
        let frame = Frame::new(Point3::new(x,y,z),Vec3::new(c*a,s*a,b),Vec3::new(-s,c,0.),&P)?;
        for major in [-0.4*scale,0.4*scale,scale] {
            let sheet = Spindle::new(frame,major,scale,&P)?;
            let mut store = GeomStore::new();
            let id = store.add_surface(Surface::Spindle(sheet))?;
            let offset = (major+scale)*k;
            let seed = frame.to_world(Vec3::new(offset,((major+scale).powi(2)-offset*offset).sqrt(),0.));
            let plane = Plane::new(Frame::from_axis(seed,frame.x()+frame.z()*slope,&P)?);
            let n = plane.frame().z();
            let section = TorusSection::spindle(plane,sheet,seed,reverse,&P)?;
            for parameter in [t, TAU*0.25, TAU*0.75] {
                let q = section.eval(parameter);
                let uv = store.project_to_surface(id,q.point,&P)?;
                prop_assert!(uv.distance < P.solver());
                prop_assert!((q.point-seed).dot(n).abs() < P.solver());
                prop_assert!(section.eval(section.parameter(q.point)).point.distance(q.point) < P.solver());
                let d = sheet.eval(uv.u,uv.v);
                let tangent = n.cross(d.du.cross(d.dv));
                prop_assert!(q.d1.length() > P.linear());
                prop_assert_eq!(tangent.dot(q.d1).is_sign_negative(),reverse);
                prop_assert!(q.d1.cross(tangent).length() < P.solver());
            }
        }
    }

    #[test]
    fn lifted_spin_preserves_pitch_and_parameter_across_the_seam(
        r in 0.01f64..3.,
        pitch in -1.0f64..1.,
        t in 0.25f64..0.75,
    ) {
        let origin=Point3::new(1.,-2.,3.);
        let generator=Curve::Line(Line::new(origin+Vec3::X*r,Vec3::Z,&P)?);
        let uv=segment(Point3::new(0.,-TAU,0.),Point3::new(pitch,TAU,0.))?;
        prop_assert!(SurfaceTrace::spun(&generator,origin,Vec3::ZERO,uv.clone(),&P).is_err());
        let path=SurfaceTrace::spun(&generator,origin,Vec3::Z,uv,&P)?.trim([0.25,0.75])?;
        let d=path.eval(t);
        let (s,c)=(TAU*(2.*t-1.)).sin_cos();
        prop_assert!(d.point.distance(origin+Vec3::new(r*c,r*s,pitch*t)) < P.solver());
        prop_assert!((d.d1-Vec3::new(-2.*TAU*r*s,2.*TAU*r*c,pitch)).length() < P.solver());
    }
}
