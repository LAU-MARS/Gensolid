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

fn regular_section(radius: f64, theta: f64, reverse: bool) -> Result<()> {
    let origin = Point3::new(-1., 2., 3.);
    let radial = Vec3::new(theta.cos(), theta.sin(), 0.);
    let frame = Frame::new(origin, Vec3::Z, radial, &P)?;
    let plane = Surface::Plane(Plane::new(frame));
    let cylinder = Surface::Cylinder(Cylinder::new(frame, 3. * radius, &P)?);
    let center = origin + frame.z() * radius;
    let ideal = Ellipse::new(
        Frame::new(center, frame.z(), frame.x(), &P)?,
        4. * radius,
        4. * radius,
        &P,
    )?;
    let ball = RollingBall::new(ideal, [&plane, &cylinder], [radius, radius], None, &P)?;
    let cut = Surface::Plane(Plane::new(Frame::new(origin, frame.y(), frame.z(), &P)?));
    let mut points = [
        ball.eval(0., 0.).point,
        ball.eval(0., 0.4).point,
        ball.eval(0., 1.).point,
    ];
    if reverse {
        points.reverse()
    }
    let curve = BlendSection::new(&ball, &cut, &points, &P)?;
    let r = curve.range();
    assert_eq!(curve.follows_normal_cross(), !reverse);
    assert!(curve.eval(r.lo).point.distance(points[0]) <= P.solver());
    assert!(curve.eval(r.hi).point.distance(points[2]) <= P.solver());
    for j in 0..=16 {
        let t = r.lo + (r.hi - r.lo) * f64::from(j) / 16.;
        let d = curve.eval(t);
        let q = frame.to_local(d.point);
        assert!(q.y.abs() < P.solver());
        assert!(((q.x - 4. * radius).hypot(q.z - radius) - radius).abs() < P.solver());
        assert!(d.d1.dot(frame.y()).abs() < P.solver());
        assert!(
            d.d1.dot(d.point - (center + frame.x() * (4. * radius)))
                .abs()
                < P.solver()
        );
    }
    let mut wrong = points;
    wrong[1] = ball.eval(PI, 0.4).point;
    assert!(BlendSection::new(&ball, &cut, &wrong, &P).is_err());
    assert!(BlendSection::new(&ball, &plane, &points, &P).is_err());
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]
    #[test]
    fn transverse_sections_keep_the_plane_and_ball_equations(
        radius in 0.01_f64..2.,
        theta in -PI..PI,
        reverse in any::<bool>(),
    ) {
        regular_section(radius,theta,reverse)?;
    }
}

#[test]
fn signed_cone_offsets_preserve_both_contacts() -> Result<()> {
    use crate::{BCurve, Cone};
    let slope: f64 = 0.5;
    let a = 4.;
    let frame = Frame::new(Point3::new(a - 1., 0., 0.), Vec3::X, Vec3::Z, &P)?;
    let cone = Surface::Cone(Cone::new(Frame::WORLD, 3., slope.atan(), &P)?);
    let plane = Surface::Plane(Plane::new(frame));
    // Rational half-angle chart of the hyperbola for t in [0, 1/2].
    let pole =
        |w: f64, y: f64, r: f64| Point3::new(a, y / w, (r / w - 3. - 1_f64.hypot(slope)) / slope);
    let points = vec![
        pole(1., 0., a),
        pole(1., a * 0.5, a),
        pole(0.75, a, 1.25 * a),
    ];
    let mut wrong = points.clone();
    wrong[1].y += 1.;
    let conic = |p| BCurve::new(2, vec![0., 0., 0., 1., 1., 1.], p, Some(vec![1., 1., 0.75]));
    let spine = conic(points)?;
    let patch = RollingBall::on_cone_plane(spine.clone(), [&cone, &plane], [1., 1.], &P)?;
    let edge = patch.contact(false)?;
    let reverse = edge.clone().reversed();
    assert!(!edge.range().periodic);
    for i in 0..=16 {
        let u = f64::from(i) / 16.;
        let point = edge.eval(u).point;
        assert!(
            cone.analytic_distance(point)
                .is_some_and(|x| x < P.solver())
        );
        assert!(point.distance(patch.eval(u, 0.).point) < P.solver());
        assert!(
            plane
                .analytic_distance(patch.eval(u, 1.).point)
                .is_some_and(|x| x < P.solver())
        );
        assert!(point.distance(reverse.eval(1. - u).point) < P.solver());
        assert!((reverse.parameter(point) - (1. - u)).abs() < P.solver());
        assert!((edge.eval(u).d1 + reverse.eval(1. - u).d1).length() < P.solver());
    }
    assert!(RollingBall::on_cone_plane(spine.clone(), [&cone, &plane], [-1., 1.], &P).is_err());
    assert!(RollingBall::on_cone_plane(spine, [&cone, &plane], [1., -1.], &P).is_err());
    assert!(RollingBall::on_cone_plane(conic(wrong)?, [&cone, &plane], [1., 1.], &P).is_err());
    Ok(())
}

#[test]
fn a_parabolic_spine_can_be_regular_without_a_global_bound() -> Result<()> {
    use crate::{BCurve, Cone};
    let slope: f64 = 0.5;
    let r = 3. + 1_f64.hypot(slope);
    let frame = Frame::new(
        Point3::new(3., 0., 0.),
        Vec3::new(1., 0., slope),
        Vec3::Y,
        &P,
    )?;
    let cone = Surface::Cone(Cone::new(Frame::WORLD, 3., slope.atan(), &P)?);
    let plane = Surface::Plane(Plane::new(frame));
    // Shifted surfaces x + slope*z = r and rho = r + slope*z give
    // z = y^2 / (4*r*slope). Restrict the arc to 1 <= y <= 3.
    let pole = |y: f64, square: f64| {
        let z = square / (4. * r * slope);
        Point3::new(r - slope * z, y, z)
    };
    let spine = BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![pole(1., 1.), pole(2., 3.), pole(3., 9.)],
        None,
    )?;
    let patch = RollingBall::on_cone_plane(spine, [&plane, &cone], [1., 1.], &P)?;
    for j in 0..=16 {
        let u = f64::from(j) / 16.;
        assert!(
            plane
                .analytic_distance(patch.eval(u, 0.).point)
                .is_some_and(|x| x < P.solver())
        );
        assert!(
            cone.analytic_distance(patch.eval(u, 1.).point)
                .is_some_and(|x| x < P.solver())
        );
    }
    Ok(())
}

#[test]
fn coaxial_cut_uses_the_alternate_chart() -> Result<()> {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let cylinder = Surface::Cylinder(Cylinder::new(Frame::WORLD, 3., &P)?);
    let center = Frame::new(Point3::new(0., 0., 1.), Vec3::Z, Vec3::X, &P)?;
    let spine = Ellipse::new(center, 4., 4., &P)?;
    let ball = RollingBall::new(spine, [&plane, &cylinder], [1., 1.], None, &P)?;
    let points = [0., 0.35, 0.7].map(|u| ball.eval(u, 0.5).point);
    let cut = Surface::Cylinder(Cylinder::new(Frame::WORLD, points[0].x, &P)?);
    let curve = BlendSection::new(&ball, &cut, &points, &P)?;
    let r = curve.range();
    assert!(curve.follows_normal_cross());
    for j in 0..=16 {
        let q = curve.eval(r.lo + (r.hi - r.lo) * f64::from(j) / 16.);
        assert!(
            cut.analytic_distance(q.point)
                .is_some_and(|x| x < P.solver())
        );
        assert!((q.point.z - points[0].z).abs() < P.solver());
        assert!(q.d1.z.abs() < P.solver());
    }
    Ok(())
}

#[test]
fn finite_regular_cylinder_spine_preserves_its_directed_limits() -> Result<()> {
    let small = Frame::from_axis(Point3::new(2., 0., 0.), Vec3::Z, &P)?;
    let large = Frame::from_axis(Point3::ORIGIN, Vec3::Y, &P)?;
    let tip = Point3::new(3., 0., 0.);
    let a = Cylinder::new(small, 1., &P)?;
    let b = Cylinder::new(large, 3., &P)?;
    let q = Point3::new(1., 0., 8_f64.sqrt());
    let full = CylinderSection::terminated(a, b, q, [tip, tip], false, &P)?;
    let ends = [1., 5.].map(|t| full.eval(t).point);
    let section = CylinderSection::terminated(a, b, q, ends, false, &P)?;
    let supports = [
        Cylinder::new(small, 0.5, &P)?,
        Cylinder::new(large, 2.5, &P)?,
    ];
    let ball = RollingBall::on_cylinders(&section, supports, [0.5, 0.5], &P)?;
    let edge = ball.contact(true)?;
    assert_eq!(edge.range(), section.range());
    assert!(!ball.ranges().0.periodic);
    let reverse = edge.clone().reversed();
    assert!(
        edge.eval(edge.range().lo)
            .point
            .distance(reverse.eval(edge.range().hi).point)
            < P.solver()
    );
    Ok(())
}

#[test]
fn line_cliff_contacts_the_guide_and_the_original_cylinder() -> Result<()> {
    let line = crate::Line::new(Point3::ORIGIN, Vec3::Z, &P)?;
    let f = Frame::from_axis(Point3::ORIGIN, Vec3::Y, &P)?;
    let support = Cylinder::new(f, 4., &P)?;
    let curve = CylinderSection::new(
        Cylinder::new(Frame::WORLD, 1., &P)?,
        Cylinder::new(f, 5., &P)?,
        Point3::new(1., 0., 24_f64.sqrt()),
        false,
        &P,
    )?;
    let ball = RollingBall::on_cliff_line(line, support, 1., true, &curve, &P)?;
    assert!(ball.contact(false).is_err());
    for j in 0..16 {
        let u = TAU * f64::from(j) / 16.;
        let rail = ball.eval(u, 0.).point;
        let face = ball.eval(u, 1.).point;
        assert!(rail.x.hypot(rail.y) < P.solver());
        assert!((face.x.hypot(face.z) - 4.).abs() < P.solver());
        assert!(ball.contact(true)?.eval(u).point.distance(face) < P.solver());
    }
    let other = crate::Line::new(Point3::new(1., 0., 0.), Vec3::Z, &P)?;
    assert!(RollingBall::on_cliff_line(other, support, 1., true, &curve, &P).is_err());
    Ok(())
}

#[test]
fn transverse_conic_cut_stays_on_the_ball_and_plane() -> Result<()> {
    let slope: f64 = 0.5;
    let a = 4.;
    let frame = Frame::new(Point3::new(a - 1., 0., 0.), Vec3::X, Vec3::Z, &P)?;
    let cone = Surface::Cone(crate::Cone::new(Frame::WORLD, 3., slope.atan(), &P)?);
    let plane = Surface::Plane(Plane::new(frame));
    // Symmetric finite hyperbola. The whole transverse arc at its
    // central parameter lies in the plane y=0.
    let pole =
        |w: f64, y: f64, r: f64| Point3::new(a, y / w, (r / w - 3. - 1_f64.hypot(slope)) / slope);
    let poles = vec![
        pole(0.75, -a, 1.25 * a),
        pole(1.25, 0., 0.75 * a),
        pole(0.75, a, 1.25 * a),
    ];
    let spine = crate::BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        poles,
        Some(vec![0.75, 1.25, 0.75]),
    )?;
    let ball = RollingBall::on_cone_plane(spine.clone(), [&cone, &plane], [1., 1.], &P)?;
    let cut = Surface::Plane(Plane::new(Frame::from_axis(Point3::ORIGIN, Vec3::Y, &P)?));
    let points = [0., 0.5, 1.].map(|v| ball.eval(0.5, v).point);
    let section = BlendSection::new(&ball, &cut, &points, &P)?;
    for i in 0..=16 {
        let u = section.range().lo + (section.range().hi - section.range().lo) * f64::from(i) / 16.;
        let q = section.eval(u);
        assert!(q.point.y.abs() < P.solver());
        assert!(q.d1.y.abs() < P.solver());
        assert!((q.point.distance(spine.eval(0.5).point) - 1.).abs() < P.solver());
    }
    Ok(())
}

#[test]
fn circular_cliff_arc_keeps_a_finite_contact_interval() -> Result<()> {
    let guide = crate::Circle::new(Frame::WORLD, 3., &P)?;
    let cylinder = Cylinder::new(Frame::WORLD, 2.5, &P)?;
    let height = 0.75_f64.sqrt();
    let witnesses =
        [-0.25_f64, 0., 0.25].map(|u| Point3::new(3.5 * u.cos(), 3.5 * u.sin(), height));
    let ball = RollingBall::on_cliff_arc(guide, cylinder, 1., false, &witnesses, &P)?;
    let edge = ball.contact(false)?;
    let r = edge.range();
    assert!(!r.periodic);
    assert!(ball.contact(true).is_err());
    for i in 0..=8 {
        let t = r.lo + (r.hi - r.lo) * f64::from(i) / 8.;
        let a = edge.eval(t).point;
        let b = ball.eval(t, 1.).point;
        assert!((a.x.hypot(a.y) - 2.5).abs() < P.solver());
        assert!((a.z - height).abs() < P.solver());
        assert!((b.x.hypot(b.y) - 3.).abs() < P.solver());
        assert!(b.z.abs() < P.solver());
        assert!((edge.parameter(a) - t).abs() < P.linear());
    }
    Ok(())
}
#[test]
fn an_inward_offset_cannot_amplify_a_spine_error_past_the_support_tube() -> Result<()> {
    let f = Frame::from_axis(Point3::ORIGIN, Vec3::Y, &P)?;
    let support = Cylinder::new(f, 2.125, &P)?;
    let r = 1.125 + P.linear() * 0.875;
    let cut = CylinderSection::new(
        Cylinder::new(Frame::WORLD, 1., &P)?,
        Cylinder::new(f, r, &P)?,
        Point3::new(1., 0., (r * r - 1.).sqrt()),
        false,
        &P,
    )?;
    let line = crate::Line::new(Point3::ORIGIN, Vec3::Z, &P)?;
    assert!(RollingBall::on_cliff_line(line, support, -1., true, &cut, &P).is_err());
    Ok(())
}
