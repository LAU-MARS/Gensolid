//! Independent vertical generator, transverse cut and invalid branch data.
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{
    BCurve, BlendSection, Cylinder, NormalOffset, PatchSection, Plane, RollingBall, Surface,
};
use gensolid_math::{Frame, Point3, Vec3};
use proptest::prelude::*;

#[test]
fn tangent_plane_reaches_a_double_endpoint_without_switching_sides() -> Result<()> {
    let p = &Precision::DEFAULT;
    let frame = Frame::new(Point3::new(0., 0.3, 0.), Vec3::X, Vec3::Z, p)?;
    let small = Cylinder::new(frame, 1.25, p)?;
    let large = Cylinder::new(Frame::WORLD, 4., p)?;
    let seed = Point3::new((16_f64 - 0.3 * 0.3).sqrt(), 0.3, 1.25);
    let branch = gensolid_geom::CylinderSection::new(small, large, seed, false, p)?;
    let ball = RollingBall::on_cylinders(
        &branch,
        [
            Cylinder::new(frame, 1., p)?,
            Cylinder::new(Frame::WORLD, 3.75, p)?,
        ],
        [0.25; 2],
        p,
    )?;
    let tip = seed - Vec3::Z * 0.25;
    let y = 0.3 + 0.75;
    let end = Point3::new((16_f64 - y * y).sqrt() * 3.75 / 4., y * 3.75 / 4., 1.);
    let plane = Surface::Plane(Plane::new(Frame::from_axis(tip, Vec3::Z, p)?));
    let other = Surface::Plane(Plane::new(Frame::from_axis(
        tip + Vec3::Z * 0.1,
        Vec3::Z,
        p,
    )?));
    let curve = BlendSection::new(&ball, &plane, &[tip, end], p)?;
    let reverse = BlendSection::new(&ball, &plane, &[end, tip], p)?;
    assert_ne!(curve.follows_normal_cross(), reverse.follows_normal_cross());
    assert!(BlendSection::new(&ball, &other, &[tip, end], p).is_err());
    assert!(BlendSection::new(&ball, &plane, &[tip, Point3::ORIGIN, end], p).is_err());
    for i in 0..=8 {
        let t = curve.range().hi * f64::from(i) / 8.;
        let q = curve.eval(t);
        assert!(q.d1.is_finite() && q.d1.length() > p.linear());
        assert!(q.point.distance(reverse.eval(-t).point) < p.solver());
        assert!(ball.project(q.point, p)?.distance < p.linear());
        assert!((q.point.z - 1.).abs() < p.solver());
    }
    Ok(())
}

fn profile(f: Frame, h: f64, r: f64, p: &Precision) -> Result<NormalOffset> {
    let line = BCurve::new(
        1,
        vec![0., 0., 1., 1.],
        vec![f.origin(), f.origin() + f.z() * h],
        None,
    )?;
    NormalOffset::swept(line, f.x(), r, p)
}

#[test]
fn construction_limits_are_not_profile_contacts() -> Result<()> {
    let p = &Precision::DEFAULT;
    let r = 0.25;
    let f = Frame::WORLD;
    let sheet = profile(f, 1., r, p)?;
    let cyl = Cylinder::new(f, 1., p)?;
    let x = (1. - r * r).sqrt();
    let q = |z| Point3::new(x, r, z);
    let chart = [q(-0.5), q(0.5), q(1.5)];
    let s = PatchSection::extrusion_cylinder(&sheet, cyl, -1., &chart, p)?;
    assert!(PatchSection::extrusion_cylinder(&sheet, cyl, 1., &chart, p).is_err());
    let mut wrong = chart;
    wrong[2].x = -x;
    assert!(PatchSection::extrusion_cylinder(&sheet, cyl, -1., &wrong, p).is_err());
    wrong[2] = chart[2] + Vec3::Y * p.linear() * 2.;
    assert!(PatchSection::extrusion_cylinder(&sheet, cyl, -1., &wrong, p).is_err());
    let support = Cylinder::new(f, 1. - r, p)?;
    assert!(RollingBall::on_extrusion_cylinder(&s, cyl, r, r, true, p).is_err());
    assert!(RollingBall::on_extrusion_cylinder(&s, support, r, -r, true, p).is_err());
    let ball = RollingBall::on_extrusion_cylinder(&s, support, r, r, true, p)?;
    let (a, b) = (ball.contact(false)?, ball.contact(true)?);
    assert_eq!(a.range(), gensolid_geom::ParamRange::bounded(0., 1.));
    assert_eq!(b.range(), s.range());
    let plane = Surface::Plane(Plane::new(Frame::from_axis(
        Point3::new(0., 0., 0.5),
        Vec3::Z,
        p,
    )?));
    let points = [0., 0.25, 0.5, 0.75, 1.].map(|v| {
        let d = Vec3::Y * (1. - v) + Vec3::new(x, r, 0.) * v;
        q(0.5) - d * (r / d.length())
    });
    let section = BlendSection::new(&ball, &plane, &points, p)?;
    for i in 0..=10 {
        let t = f64::from(i) / 10.;
        let point = section.eval(t).point;
        assert!((point.z - 0.5).abs() <= p.solver());
        assert!((point.distance(q(0.5)) - r).abs() <= p.solver());
    }
    Ok(())
}

#[test]
fn both_endpoints_on_the_cylinder_but_the_middle_has_no_root() -> Result<()> {
    let p = &Precision::DEFAULT;
    let c = BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(0., 3., 0.5),
            Point3::new(0., 0., 1.),
        ],
        None,
    )?;
    let sheet = NormalOffset::swept(c, Vec3::X, 0.01, p)?;
    let ends = [0., 1.].map(|u| {
        let q = sheet.eval(u, 0.).point;
        q + Vec3::X * (1. - q.y * q.y).sqrt()
    });
    let cyl = Cylinder::new(Frame::WORLD, 1., p)?;
    assert!(PatchSection::extrusion_cylinder(&sheet, cyl, -1., &ends, p).is_err());
    Ok(())
}

#[test]
fn tilted_axial_line_preserves_its_small_radial_clearance() -> Result<()> {
    let p = &Precision::DEFAULT;
    let theta = -2.452639865812173_f64;
    let z = Vec3::new(theta.sin(), 0., theta.cos());
    let f = Frame::new(Point3::new(1., -2., 3.), z, Vec3::Y, p)?;
    let r = 0.01;
    let radius = r + p.linear() * 8.;
    let sheet = profile(f, 0.1, r, p)?;
    let cylinder = Cylinder::new(f, radius, p)?;
    let x = ((radius - r) * (radius + r)).sqrt();
    let point = |t| f.origin() + f.x() * x + f.y() * r + z * (0.1 * t);
    let chart = [point(0.), point(0.5), point(1.)];
    let curve = PatchSection::extrusion_cylinder(&sheet, cylinder, -1., &chart, p)?;
    for u in [0., 0.125, 0.25, 0.5, 0.75, 1.] {
        assert!(curve.eval(u).point.distance(point(u)) <= p.solver());
    }
    Ok(())
}

proptest! {
    #[test]
    fn oriented_contacts_in_rotated_frames(h in 0.1_f64..5.,r in 0.01_f64..0.4,
        theta in -std::f64::consts::PI..std::f64::consts::PI,reverse in any::<bool>(),near in any::<bool>()) {
        let p=&Precision::DEFAULT;
        let z=Vec3::new(theta.sin(),0.,theta.cos());
        let f=Frame::new(Point3::new(1.,-2.,3.),z,Vec3::Y,p)?;
        let radius=if near {r+p.linear()*8.} else {1.};
        let cyl=Cylinder::new(f,radius,p)?;
        let sheet=profile(f,h,r,p)?;
        let x=((radius-r)*(radius+r)).sqrt();
        let q=|t|f.origin()+f.x()*x+f.y()*r+z*(h*t);
        let mut points=[q(0.),q(0.5),q(1.)];
        if reverse {points.reverse();}
        let s=PatchSection::extrusion_cylinder(&sheet,cyl,if reverse{1.}else{-1.},&points,p)?;
        let support=Cylinder::new(f,radius+r,p)?;
        let ball=RollingBall::on_extrusion_cylinder(&s,support,-r,r,true,p)?;
        for i in 0..=4 {
            let u=f64::from(i)/4.;
            let t=if reverse{-u}else{u};
            let c=s.eval(t);
            prop_assert!(c.point.distance(q(u))<=p.solver());
            let a=ball.eval(t,0.);
            let b=ball.eval(t,1.);
            prop_assert!(a.point.distance(q(u)-f.y()*r)<=p.solver());
            prop_assert!(((b.point-f.origin()).cross(z).length()-support.radius()).abs()<=p.solver());
            let n=a.normal(p).ok_or_else(||Error::degenerate("missing contact normal"))?;
            prop_assert!(n.cross(f.y()).length()<=p.angular());
        }
    }
}
