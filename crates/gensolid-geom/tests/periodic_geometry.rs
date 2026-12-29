//! Seam, component and inverse checks for native periodic carriers.
use gensolid_core::{Precision, Result};
use gensolid_geom::{BCurve, BSurface, Cylinder, CylinderSection};
use gensolid_math::{Frame, Point3, Vec3};
use proptest::prelude::*;
use std::f64::consts::TAU;

const P: Precision = Precision::DEFAULT;

#[test]
fn closed_nonuniform_curve_wraps_and_retains_direction() -> Result<()> {
    let curve = |end| {
        BCurve::new(
            2,
            vec![2., 2., 2., 3., 5., 5., 5.],
            vec![
                Point3::ORIGIN,
                Point3::new(1., 0., 0.),
                Point3::new(0., 1., 0.),
                end,
            ],
            Some(vec![1., 2., 3., 1.]),
        )
    };
    let closed = curve(Point3::ORIGIN)?.into_periodic(&P)?;
    let reverse = closed.reversed()?;
    assert!(reverse.range().periodic);
    for t in [2., 2.5, 4.25, 5.] {
        let a = closed.eval(t);
        let b = closed.eval(t - 6.);
        assert!(a.point.distance(b.point) < P.solver());
        assert!((a.d1 - b.d1).length() < P.solver());
        assert!(reverse.eval(7. - t).point.distance(a.point) < P.solver());
    }
    assert!(curve(Point3::new(0., 0., 1.))?.into_periodic(&P).is_err());
    Ok(())
}

#[test]
fn rational_surface_checks_the_entire_seam() -> Result<()> {
    for fixed_u in [true, false] {
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..4 {
            for j in 0..4 {
                let (k, l) = if fixed_u { (i, j) } else { (j, i) };
                points.push(Point3::new(
                    f64::from(k % 3),
                    f64::from((k % 3) * (k % 3)),
                    f64::from(l),
                ));
                weights.push(f64::from(1 + k % 3 + l));
            }
        }
        let make = |points, weights| {
            BSurface::new(
                2,
                2,
                vec![0., 0., 0., 1., 2., 2., 2.],
                vec![0., 0., 0., 1., 2., 2., 2.],
                4,
                4,
                points,
                Some(weights),
            )?
            .with_periods(fixed_u, !fixed_u, &P)
        };
        let surface = make(points.clone(), weights.clone())?;
        let profile = surface.iso_curve(!fixed_u, 1.)?;
        assert!(profile.range().periodic);
        let q = profile.eval(0.5).point;
        let s = if fixed_u {
            surface.eval(-1.5, 1.)
        } else {
            surface.eval(1., -1.5)
        };
        assert!(q.distance(s.point) < P.solver());
        assert!(q.distance(surface.iso_curve(fixed_u, 2.5)?.eval(1.).point) < P.solver());
        let middle = if fixed_u { 13 } else { 7 };
        weights[middle] += 1.;
        assert!(make(points.clone(), weights.clone()).is_err());
        weights[middle] -= 1.;
        points[middle].y += 1.;
        assert!(make(points, weights).is_err());
    }
    Ok(())
}

#[test]
fn singular_or_inconsistent_cylinders_are_rejected() -> Result<()> {
    let a = Cylinder::new(Frame::WORLD, 1., &P)?;
    assert!(CylinderSection::new(a, a, Point3::new(1., 0., 0.), false, &P).is_err());
    for distance in [1., 1. + P.linear() / 2., 3., 3. + P.linear()] {
        let b = Cylinder::new(
            Frame::from_axis(Point3::new(distance, 0., 0.), Vec3::Y, &P)?,
            2.,
            &P,
        )?;
        let seed = Point3::new(if distance < 2. { -1. } else { 1. }, 0., 0.);
        assert!(CylinderSection::new(a, b, seed, false, &P).is_err());
    }
    let b = Cylinder::new(Frame::from_axis(Point3::ORIGIN, Vec3::Y, &P)?, 2., &P)?;
    assert!(CylinderSection::new(a, b, Point3::ORIGIN, false, &P).is_err());
    Ok(())
}

fn radial(c: Cylinder, q: Point3) -> Vec3 {
    let d = q - c.frame().origin();
    d - c.frame().z() * d.dot(c.frame().z())
}

proptest! {
    #[test]
    fn both_types_of_cylinder_section_are_regular_and_oriented(
        angle in 0.0..TAU,
        tilt in 0.0..TAU,
        translate in prop::array::uniform3(-2.0..2.0),
        skew in -1.0f64..1.,
        sign in prop::sample::select(vec![-1.,1.]),
        radius in 0.01f64..2.,
        u in 0.05f64..0.95,
        t in -TAU..TAU,
        reverse in any::<bool>(),
        swap in any::<bool>()
    ){
        let (s,c)=angle.sin_cos();
        let (v,w)=tilt.sin_cos();
        let [x,y,z]=translate;
        let frame=Frame::new(Point3::new(x,y,z),Vec3::new(c*v,s*v,w),Vec3::new(-s,c,0.),&P)?;
        let big=Cylinder::new(frame,2.*radius,&P)?;
        let axis=frame.y()+frame.z()*skew;
        let n=frame.x()*sign;
        for (r,d) in [(radius,radius*u),(radius,radius*(1.+2.*u)),(2.*radius,4.*radius*u)]{
            let small=Cylinder::new(Frame::from_axis(frame.origin()+n*d,axis,&P)?,r,&P)?;
            let (a,b)=if swap{(big,small)}else{(small,big)};
            for side in [-1.,1.]{
                let x=d-r;
                let h=side*(big.radius().powi(2)-x*x).sqrt();
                let seed=frame.origin()+n*x+axis*h;
                let curve=CylinderSection::new(a,b,seed,reverse,&P)?;
                for parameter in [t,0.,TAU*0.25,TAU*0.5,TAU*0.75]{
                    let q=curve.eval(parameter);
                    prop_assert!(q.point.distance(curve.eval(curve.parameter(q.point)).point)<P.solver());
                    let na=radial(a,q.point);
                    let nb=radial(b,q.point);
                    prop_assert!((na.length()-a.radius()).abs()<P.solver());
                    prop_assert!((nb.length()-b.radius()).abs()<P.solver());
                    let tangent=na.cross(nb);
                    prop_assert!(q.d1.length()>P.linear());
                    prop_assert!(tangent.cross(q.d1).length()<P.solver());
                    prop_assert_eq!(tangent.dot(q.d1).is_sign_negative(),reverse);
                }
            }
        }
    }
}
