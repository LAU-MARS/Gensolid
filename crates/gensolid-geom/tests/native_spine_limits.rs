//! A common contact on perpendicular offset supports is a collapsed
//! section. Closing that end must leave the regular chart unchanged.
use gensolid_core::Precision;
use gensolid_geom::{Cylinder, RollingBall, Surface, Torus};
use gensolid_math::{Frame, Point3, Vec3};
use proptest::prelude::*;
use std::f64::consts::{FRAC_PI_2, TAU};

const P: Precision = Precision::DEFAULT;

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]
    #[test]
    fn perpendicular_contact_closes_at_the_common_tip(
        origin in prop::array::uniform3(-1.0..1.0),
        angle in -TAU..TAU,
        r in 0.05f64..2.,
        reverse in any::<bool>(),
        v in 0.0..1_f64,
    ) {
        let [x,y,z]=origin;
        let frame=Frame::from_axis(Point3::new(x,y,z),Vec3::new(angle.cos(),angle.sin(),1.),&P)?;
        let other=Frame::from_axis(frame.origin(),frame.x(),&P)?;
        let c=Surface::Cylinder(Cylinder::new(other,r,&P)?);
        let t=Surface::Torus(Torus::new(frame,4.*r,r,&P)?);
        let point=|u:f64|{
            let (s,c)=u.sin_cos();
            frame.to_world(Vec3::new((16.+12.*c).sqrt(),1.5*c,1.5*s)*r)
        };
        let mut points=[2.,2.5,3.].map(point);
        let mut tips=[Some(point(FRAC_PI_2)),None];
        if reverse {
            points.reverse();
            tips.reverse();
        }
        let ball=RollingBall::on_torus_arc([&c,&t],[0.5*r;2],&points,&P)?;
        let u=ball.ranges().0.lo.midpoint(ball.ranges().0.hi);
        let closed=ball.clone().with_contact_limits(tips,&P)?;
        let (range,_)=closed.ranges();
        let end=if reverse {range.hi}else{range.lo};
        let contact=closed.eval(end,v);
        let expected=frame.to_world(Vec3::new(4.,0.,1.)*r);
        prop_assert!(contact.point.distance(expected)<=P.solver());
        prop_assert!(contact.du.is_finite() && contact.dv.length()<=P.solver());
        prop_assert_eq!(ball.eval(u,v).point,closed.eval(u,v).point);
        prop_assert!(closed.trace_bounds().is_err());
        let wrong=tips.map(|tip|tip.map(|a|a+frame.z()*r));
        prop_assert!(ball.clone().with_contact_limits(wrong,&P).is_err());
        tips.reverse();
        prop_assert!(ball.with_contact_limits(tips,&P).is_err());
    }
}
