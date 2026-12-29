use super::*;
use crate::Plane;
use gensolid_math::Frame;
use proptest::prelude::*;

const P: Precision = Precision::DEFAULT;

#[test]
fn offset_torus_contacts_keep_the_original_minor_radius() -> Result<()> {
    use crate::Torus;
    let torus = Surface::Torus(Torus::new(Frame::WORLD, 4., 1., &P)?);
    let plane = Surface::Plane(Plane::new(Frame::from_axis(
        Point3::new(-0.25, 0., 0.),
        Vec3::X,
        &P,
    )?));
    let seed = CurveDerivs {
        point: Point3::new(0., 5.25, 0.),
        d1: Vec3::Z,
    };
    let patch = RollingBall::on_torus([&plane, &torus], [0.25, 0.25], seed, &P)?;
    for t in [0., 1., 2., 3., 4., 5., 6.] {
        let a = patch.contact(false)?.eval(t);
        let edge = patch.contact(true)?;
        let b = edge.eval(t);
        assert!((a.point.x + 0.25).abs() < P.solver());
        let radial = b.point.x.hypot(b.point.y);
        assert!(((radial - 4.).hypot(b.point.z) - 1.).abs() < P.solver());
        assert!(b.point.distance(edge.eval(edge.parameter(b.point)).point) < P.solver());
        assert!(b.point.distance(patch.eval(t, 1.).point) < P.solver());
        assert!((b.d1 - patch.eval(t, 1.).du).length() < P.solver());
    }
    let wrong = CurveDerivs {
        d1: Vec3::X,
        ..seed
    };
    assert!(RollingBall::on_torus([&plane, &torus], [0.25, 0.25], wrong, &P).is_err());
    let frame = Frame::from_axis(Point3::new(4., 0., 0.), Vec3::Z, &P)?;
    let c = Surface::Cylinder(Cylinder::new(frame, 0.5, &P)?);
    let seed = CurveDerivs {
        point: Point3::new(4.75, 0., 1.),
        d1: Vec3::Y,
    };
    let blend = RollingBall::on_torus([&torus, &c], [0.25, 0.25], seed, &P)?;
    let contact = blend.contact(true)?;
    let q = Point3::new(4.5, 0., 1.);
    let u = contact.parameter(q);
    assert!(q.distance(blend.eval(u, 1.).point) < P.solver());
    assert!(q.distance(contact.eval(u).point) < P.solver());
    let tangent = Surface::Cylinder(Cylinder::new(frame, 1., &P)?);
    assert!(RollingBall::on_torus([&torus, &tangent], [0.25, 0.25], seed, &P).is_err());
    Ok(())
}

#[test]
fn two_tips_identify_one_elliptic_half_period() -> Result<()> {
    let a = Surface::Cylinder(Cylinder::new(Frame::WORLD, 3., &P)?);
    let b = Surface::Cylinder(Cylinder::new(
        Frame::from_axis(Point3::ORIGIN, Vec3::X, &P)?,
        3.,
        &P,
    )?);
    let spine = Ellipse::new(
        Frame::new(Point3::ORIGIN, Vec3::X - Vec3::Z, Vec3::X + Vec3::Z, &P)?,
        2. * 2f64.sqrt(),
        2.,
        &P,
    )?;
    let first = Point3::new(0., -2., 0.);
    let last = Point3::new(0., 2., 0.);
    let blend = RollingBall::new(spine, [&a, &b], [-1., -1.], Some([first, last]), &P)?;
    let range = blend.ranges().0;
    assert!(!range.periodic);
    for u in [range.lo, range.hi] {
        assert!(blend.eval(u, 0.).point.distance(blend.eval(u, 1.).point) < P.solver());
    }
    let q = blend.eval((range.lo + range.hi) / 2., 0.5);
    assert!(q.point.x.is_sign_negative());
    assert!(blend.project(q.point, &P)?.distance < P.linear());
    for limits in [None, Some([first, first]), Some([Point3::ORIGIN, last])] {
        assert!(RollingBall::new(spine, [&a, &b], [-1., -1.], limits, &P).is_err());
    }
    Ok(())
}

#[test]
fn a_singular_spine_does_not_define_a_periodic_contact() -> Result<()> {
    let small = Frame::from_axis(Point3::new(2., 0., 0.), Vec3::Z, &P)?;
    let large = Frame::from_axis(Point3::ORIGIN, Vec3::Y, &P)?;
    let tip = Point3::new(3., 0., 0.);
    let section = CylinderSection::terminated(
        Cylinder::new(small, 1., &P)?,
        Cylinder::new(large, 3., &P)?,
        Point3::new(1., 0., 8f64.sqrt()),
        [tip, tip],
        false,
        &P,
    )?;
    let supports = [
        Cylinder::new(small, 0.5, &P)?,
        Cylinder::new(large, 2.5, &P)?,
    ];
    assert!(RollingBall::on_cylinders(&section, supports, [0.5, 0.5], &P).is_err());
    Ok(())
}

#[test]
fn wrong_offset_or_unrelated_support_is_rejected() -> Result<()> {
    let a = Cylinder::new(Frame::WORLD, 2., &P)?;
    let frame = Frame::from_axis(Point3::ORIGIN, Vec3::Y, &P)?;
    let b = Cylinder::new(frame, 4., &P)?;
    let seed = Point3::new(2., 0., 12f64.sqrt());
    let spine = CylinderSection::new(a, b, seed, false, &P)?;
    let supports = [
        Cylinder::new(Frame::WORLD, 1., &P)?,
        Cylinder::new(frame, 3., &P)?,
    ];
    assert!(RollingBall::on_cylinders(&spine, supports, [1., -1.], &P).is_err());
    assert!(RollingBall::on_cylinders(&spine, supports, [1., 1. + P.solver()], &P).is_err());
    assert!(RollingBall::on_cylinders(&spine, [a, a], [P.linear(), P.linear()], &P).is_err());
    let translated = Frame::from_axis(
        Point3::ORIGIN + Vec3::X * P.default_local() * 4.,
        Vec3::Y,
        &P,
    )?;
    let shifted = Cylinder::new(translated, 3., &P)?;
    assert!(RollingBall::on_cylinders(&spine, [supports[0], shifted], [1., 1.], &P).is_err());
    Ok(())
}

proptest! {
    #[test]
    fn inclined_plane_contacts_are_tangent_and_periodic(
        azimuth in 0.0..TAU,
        tilt in 0.0..TAU,
        shift in prop::array::uniform3(-3.0..3.0),
        slope in 0.1f64..1.,
        r in 0.01f64..2.,
        u in -TAU..TAU,
        v in 0f64..1.,
    ){
        let (s,c)=azimuth.sin_cos();
        let (a,b)=tilt.sin_cos();
        let [x,y,z]=shift;
        let f=Frame::new(Point3::new(x,y,z),Vec3::new(c*a,s*a,b),Vec3::new(-s,c,0.),&P)?;
        let o=f.origin();
        let bf=Frame::new(o,f.z()-f.x()*slope,f.x()+f.z()*slope,&P)?;
        let spine=Ellipse::new(bf,4.*r*(1.+slope*slope).sqrt(),4.*r,&P)?;
        let plane=Surface::Plane(Plane::new(Frame::from_axis(o-bf.z()*r,bf.z(),&P)?));
        let cylinder=Surface::Cylinder(Cylinder::new(f,3.*r,&P)?);
        let blend=RollingBall::new(spine,[&plane,&cylinder],[r,r],None,&P)?;
        let point=blend.eval(u,v);
        let center=spine.eval(u);
        prop_assert!((point.point.distance(center.point)-r).abs()<P.solver());
        prop_assert!(point.point.distance(blend.eval(u+TAU,v).point)<P.solver());
        let n=point.normal(&P).ok_or_else(unsupported)?;
        prop_assert!(n.cross(point.point-center.point).length()<P.solver());
        let q=blend.eval(u,0.);
        prop_assert!(((q.point-o).dot(bf.z())+r).abs()<P.solver());
        prop_assert!(q.normal(&P).ok_or_else(unsupported)?.cross(bf.z()).length()<P.solver());
        let q=blend.eval(u,1.);
        let delta=q.point-o;
        let radial=delta-f.z()*delta.dot(f.z());
        prop_assert!((radial.length()-3.*r).abs()<P.solver());
        prop_assert!(q.normal(&P).ok_or_else(unsupported)?.cross(radial).length()<P.solver());
    }

    #[test]
    fn intersection_contact_recovers_parameters_and_derivatives(
        origin in prop::array::uniform3(-2.0..2.0),
        azimuth in 0.0..TAU,
        tilt in 0.0..TAU,
        r in 0.01f64..2.,
        reverse in any::<bool>(),
        u in -TAU..TAU,
        v in 0f64..1.,
    ){
        let (s,c)=azimuth.sin_cos();
        let (a,b)=tilt.sin_cos();
        let [x,y,z]=origin;
        let f=Frame::new(Point3::new(x,y,z),Vec3::new(c*a,s*a,b),Vec3::new(-s,c,0.),&P)?;
        let g=Frame::from_axis(f.origin(),f.y(),&P)?;
        let supports=[Cylinder::new(f,2.*r,&P)?,Cylinder::new(g,6.*r,&P)?];
        let seed=f.origin()+f.x()*(3.*r)+f.z()*(4.*r);
        let spine=CylinderSection::new(Cylinder::new(f,3.*r,&P)?,Cylinder::new(g,5.*r,&P)?,seed,reverse,&P)?;
        let ball=RollingBall::on_cylinders(&spine,supports,[r,-r],&P)?;
        for (side,t,c) in [(false,0.,supports[0]),(true,1.,supports[1])] {
            let edge=ball.contact(side)?;
            let x=edge.eval(u);
            let q=ball.eval(u,t);
            prop_assert!(x.point.distance(q.point)<P.solver());
            prop_assert!((x.d1-q.du).length()<P.solver());
            prop_assert!((x.point.distance(spine.eval(u).point)-r).abs()<P.solver());
            prop_assert!(x.point.distance(edge.eval(edge.parameter(x.point)).point)<P.solver());
            let d=c.frame().to_local(x.point);
            prop_assert!((d.x.hypot(d.y)-c.radius()).abs()<P.solver());
            let backward=edge.reversed().eval(-u);
            prop_assert!((x.d1+backward.d1).length()<P.solver());
        }
        let y=ball.eval(u,v);
        let normal=y.normal(&P).ok_or_else(unsupported)?;
        prop_assert!(normal.cross(y.point-spine.eval(u).point).length()<P.solver());
    }
}
