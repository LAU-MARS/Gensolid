//! Fraction mapping and seam behaviour of two independent trims.
use gensolid_core::{Precision, Result};
use gensolid_geom::{
    BCurve, Circle, Curve, Cylinder, GeomStore, Line, PairedTrace, ParamRange, ProjectionKind,
    Surface, SurfaceTrace,
};
use gensolid_math::{Frame, Point3, Vec3};
use proptest::prelude::*;
use std::f64::consts::TAU;

const P: Precision = Precision::DEFAULT;

#[test]
fn both_sets_of_knots_survive_independent_trimming() -> Result<()> {
    let spline = |lo: f64, hi: f64, f: f64, y| {
        BCurve::new(
            1,
            vec![lo, lo, lo + f * (hi - lo), hi, hi],
            vec![
                Point3::new(0., y, 0.),
                Point3::new(f, y, 0.),
                Point3::new(1., y, 0.),
            ],
            None,
        )
    };
    let d = P.linear() * 0.75;
    let a = Curve::BCurve(spline(-1., 1., 0.375, d)?);
    let b = Curve::BCurve(spline(3., 7., 0.625, -d)?);
    let pair = PairedTrace::new(
        a,
        ParamRange::bounded(-0.5, 0.5),
        b,
        ParamRange::bounded(4., 6.),
    )?;
    let c = Curve::PairedTrace(Box::new(pair));
    assert_eq!(c.parameter_knots(), Some(&[0., 0.25, 0.75, 1.][..]));
    assert_eq!(c.range(), ParamRange::bounded(0., 1.));
    let mut g = GeomStore::new();
    let id = g.add_curve(c)?;
    for t in [0., 0.125, 0.5, 0.9, 1.] {
        let point = Point3::new(0.25 + t * 0.5, 0., 0.);
        let sample = g.eval_curve(id, t)?;
        assert!(sample.point.distance(point) < P.solver());
        assert!((sample.d1 - Vec3::X * 0.5).length() < P.solver());
        let q = g.project_to_curve(id, point, &P)?;
        assert_eq!(q.kind, ProjectionKind::NumericalCandidate);
        assert!(q.distance <= P.solver());
    }
    Ok(())
}

#[test]
fn a_closed_centre_cannot_hide_two_open_seams() -> Result<()> {
    let r = ParamRange::bounded(0., 1.);
    let a = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X, &P)?);
    let b = Curve::Line(Line::new(Point3::ORIGIN, -Vec3::X, &P)?);
    let pair = PairedTrace::new(a.clone(), r, b.clone(), r)?;
    assert!(pair.clone().into_periodic(&P).is_err());
    let nested = Curve::PairedTrace(Box::new(pair));
    assert!(PairedTrace::new(nested.clone(), r, a.clone(), r).is_err());
    assert!(
        SurfaceTrace::swept(
            &nested,
            Vec3::Z,
            BCurve::new(
                1,
                vec![0., 0., 1., 1.],
                vec![Point3::ORIGIN, Point3::new(1., 0., 0.)],
                None,
            )?
        )
        .is_err()
    );
    for bad in [
        ParamRange::UNBOUNDED,
        ParamRange::bounded(1., 0.),
        ParamRange::bounded(0., 0.),
    ] {
        assert!(PairedTrace::new(a.clone(), bad, b.clone(), r).is_err());
    }
    Ok(())
}

#[test]
fn physical_seam_is_checked_before_wrapping_the_uv_spline() -> Result<()> {
    let uv = BCurve::new(
        1,
        vec![0., 0., 0.5, 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(1., 0., 0.),
            Point3::new(P.default_local(), 0., 0.),
        ],
        None,
    )?
    .into_periodic(&P)?;
    // The UV endpoints are within linear precision. The radius amplifies
    // the angular discrepancy beyond that precision on the cylinder.
    let s = Surface::Cylinder(Cylinder::new(Frame::WORLD, 8., &P)?);
    let c = Curve::SurfaceTrace(Box::new(SurfaceTrace::new(&s, uv)?));
    let r = c.range();
    let pair = PairedTrace::new(c.clone(), r, c, r)?;
    assert!(pair.into_periodic(&P).is_err());
    Ok(())
}

proptest! {
    #[test]
    fn common_circular_trace_scales_derivatives_in_random_frames(
        radius in 0.01f64..5., tilt in -1.0f64..1., x in -5.0f64..5., t in 0.0f64..1.,
        offset in 0.0f64..1.
    ) {
        let f = Frame::from_axis(Point3::new(x,x,0.),Vec3::new(tilt,1.,1.),&P)?;
        let delta = P.linear()*offset;
        let c = Curve::Circle(Circle::new(f,radius-delta,&P)?);
        let s = Surface::Cylinder(Cylinder::new(f,radius+delta,&P)?);
        let uv = BCurve::new(1,vec![2.,2.,6.,6.], vec![Point3::ORIGIN,Point3::new(TAU,0.,0.)],None)?;
        let other = Curve::SurfaceTrace(Box::new(SurfaceTrace::new(&s,uv)?));
        let pair = PairedTrace::new(c,ParamRange::FULL_TURN,other,ParamRange::bounded(2.,6.))?.into_periodic(&P)?;
        let exact = Circle::new(f,radius,&P)?.eval(TAU*t);
        let q = pair.eval(t);
        prop_assert!(pair.range().periodic);
        prop_assert!(q.point.distance(exact.point) < P.solver());
        prop_assert!((q.d1 - exact.d1 * TAU).length() < P.solver());
        prop_assert!(q.point.distance(pair.eval(t-1.).point) < P.solver());
    }
}
