use super::*;
use crate::{Cylinder, CylinderSection, Surface, Torus};
use gensolid_math::Frame;
use proptest::prelude::*;

const P: Precision = Precision::DEFAULT;
fn example(frame: Frame, r: f64, reverse: bool) -> Result<(RollingBall, CylinderSection)> {
    let g = Frame::from_axis(frame.origin(), frame.y(), &P)?;
    let seed = frame.origin() + frame.x() * (3. * r) + frame.z() * (4. * r);
    let path = CylinderSection::new(
        Cylinder::new(frame, 3. * r, &P)?,
        Cylinder::new(g, 5. * r, &P)?,
        seed,
        reverse,
        &P,
    )?;
    let ball = RollingBall::on_cylinders(
        &path,
        [
            Cylinder::new(frame, 2. * r, &P)?,
            Cylinder::new(g, 6. * r, &P)?,
        ],
        [r, -r],
        &P,
    )?;
    Ok((ball, path))
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]
    #[test]
    fn two_chords_share_the_exact_tangent_across_a_periodic_cut(
        origin in prop::array::uniform3(-1.0..1.0),
        angle in -TAU..TAU,
        r in 0.02..1_f64,
        v in 0.0..1_f64,
        scale in 0.5..2_f64,
        reverse in any::<bool>(),
    ){
        let [x,y,z]=origin;
        let f=Frame::from_axis(Point3::new(x,y,z),Vec3::new(angle.cos(),angle.sin(),1.),&P)?;
        let (ball,path)=example(f,r,reverse)?;
        let [a,b,c]=[-0.6,0.1,0.9].map(|u|path.eval(u).point);
        let [left,right]=[b-a,c-b].map(|x|x/x.length());
        let tangent=path.eval(0.1).d1;
        let factor=scale*tangent.dot(left)/tangent.dot(right);
        let start=-r;
        let join=start+scale*b.distance(a);
        let mapped=ball.clone().with_spine_chart(&[a,b,c],start,scale,&P)?;
        let expected=ball.eval(0.1,v);
        let actual=mapped.eval(join,v);
        prop_assert!(expected.point.distance(actual.point)<=P.solver());
        prop_assert!((actual.du*(scale*tangent.dot(left))-expected.du).length()<=P.solver());
        prop_assert!((mapped.eval(join.next_down(),v).du-actual.du).length()<=P.solver());
        prop_assert!((actual.dv-expected.dv).length()<=P.solver());
        let mid=join+factor*(path.eval(0.4).point-b).dot(right);
        prop_assert!(mapped.eval(mid,v).point.distance(ball.eval(0.4,v).point)<=P.solver());
        prop_assert!(mapped.crosses_join(start,mid));
        prop_assert!(!mapped.crosses_join(join,mid));
        prop_assert!(actual.du.length()<=mapped.trace_bounds()?[0]);
    }
}

#[test]
fn ambiguous_or_unrelated_chart_is_rejected() -> Result<()> {
    let (ball, path) = example(Frame::WORLD, 1., false)?;
    let [a, b, c] = [0.1, 0.5, 1.].map(|u| path.eval(u).point);
    for points in [[a, a, b], [a, c, b], [c, b, a], [a, b + Vec3::Z, c]] {
        assert!(ball.clone().with_spine_chart(&points, 0., 1., &P).is_err());
    }
    assert!(ball.with_spine_chart(&[a, b, c], 0., 0., &P).is_err());
    Ok(())
}

#[test]
fn only_the_regular_side_of_a_double_contact_is_admitted() -> Result<()> {
    let f = Frame::from_axis(Point3::new(4., 0., 0.), Vec3::Z, &P)?;
    let c = Surface::Cylinder(Cylinder::new(f, 1., &P)?);
    let t = Surface::Torus(Torus::new(Frame::WORLD, 4., 1., &P)?);
    let point = |u: f64| {
        let (s, c) = u.sin_cos();
        let (x, y) = (4. + 1.25 * c, 1.25 * s);
        let rho = x.hypot(y);
        Point3::new(x, y, s.signum() * ((5.25 - rho) * (rho - 2.75)).sqrt())
    };
    let good = [0.1, 0.7, 1.4].map(point);
    let arc = |points: &[Point3]| RollingBall::on_torus_arc([&c, &t], [0.25; 2], points, &P);
    let patch = arc(&good)?;
    let (range, _) = patch.ranges();
    let bounds = patch.trace_bounds()?;
    for j in 0..=32 {
        let u = range.lo + (range.hi - range.lo) * f64::from(j) / 32.;
        let a = patch.eval(u, 0.);
        let b = patch.eval(u, 1.);
        assert!((a.point.distance(Point3::new(4., 0., a.point.z)) - 1.).abs() <= P.solver());
        assert!(((b.point.x.hypot(b.point.y) - 4.).hypot(b.point.z) - 1.).abs() <= P.solver());
        assert!(b.du.length() <= bounds[0]);
    }
    assert!(arc(&[point(-0.3), point(0.3)]).is_err());
    assert!(arc(&[good[0], good[2], good[1]]).is_err());
    let mut chart = patch.with_spine_chart(&good, 0., 1., &P)?;
    let u = chart.ranges().0.hi;
    let contact = chart.eval(u, 1.).point;
    let extended = chart
        .clone()
        .with_chart_limits([Some(point(0.)), None], &P)?;
    let lower = extended.ranges().0.lo;
    assert!(lower < 0. && extended.trace_bounds().is_err());
    for v in [0., 0.25, 0.5, 1.] {
        let limit = extended.eval(lower, v);
        assert!(limit.point.distance(Point3::new(5., 0., 0.)) <= P.solver());
        assert!(limit.du.is_finite() && limit.dv.is_finite());
        assert_eq!(
            extended.eval(u * 0.5, v).point,
            chart.eval(u * 0.5, v).point
        );
    }
    assert!(
        chart
            .clone()
            .with_chart_limits([Some(point(0.) + Vec3::Z), None], &P)
            .is_err()
    );
    chart.include_transverse_arc(1.25)?;
    assert!(chart.eval(u, 1.).point.distance(contact) <= P.solver());
    assert!(chart.eval(u, 1.25).du.length() <= chart.trace_bounds()?[0]);
    assert!(chart.include_transverse_arc(-0.75).is_err());
    Ok(())
}
