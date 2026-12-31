use super::*;
use gensolid_geom::{Plane, Surface};
use gensolid_math::{Frame, Vec3};
use proptest::prelude::*;

fn segment(a: f64, b: f64) -> Result<BCurve> {
    BCurve::new(
        1,
        vec![0., 0., 1., 1.],
        vec![Point3::new(a, 0., 0.), Point3::new(b, 0., 0.)],
        None,
    )
}

fn open_pair(frame: Frame, curves: [BCurve; 2]) -> [Side; 2] {
    let plane = Plane::new(frame);
    curves.map(|uv| {
        let endpoints = [uv.range().lo, uv.range().hi].map(|t| {
            let q = uv.eval(t).point;
            plane.eval(q.x, q.y).point
        });
        Side {
            id: 0,
            surface: 0,
            uv,
            endpoints,
        }
    })
}

proptest! {
    #[test]
    fn only_the_subarcs_inside_the_endpoint_balls_are_restricted(
        origin in prop::array::uniform3(-1_f64..1.),
        angle in -3_f64..3.,
        length in 0.125_f64..2.,
        scale in 4_f64..256.,
        reverse in any::<bool>(),
    ){
        let p=Precision::DEFAULT;
        let tol=p.linear()*scale;
        let gap=3.*tol;
        let frame=Frame::new(Point3::new(origin[0],origin[1],origin[2]),Vec3::new(angle.sin(),angle.cos(),0.),Vec3::Z,&p)?;
        let surfaces=BTreeMap::from([(0, Support::Surface(Surface::Plane(Plane::new(frame))))]);
        let at=|u|frame.origin()+frame.x()*u;
        let mut sides=open_pair(frame,[segment(0.,length)?,segment(gap,length+gap)?]);
        if reverse { sides.reverse(); }
        let original=sides.each_ref().map(|s|s.endpoints);
        let balls=[0.,length].map(|t|(at(t+gap*0.5),gap*0.75));
        let (curve,r)=resolve_open(&mut sides,&surfaces,balls,tol,&p)?;
        prop_assert_eq!(sides.each_ref().map(|s|s.endpoints),original);
        for i in 0..=16 {
            let f=f64::from(i)/16.;
            let q=curve.eval(r.lo+f*(r.hi-r.lo)).point;
            prop_assert!(q.distance(at(gap+f*(length-gap)))<=tol);
            for side in &sides{
                let span=side.uv.range();
                let u=side.uv.eval(span.lo+f*(span.hi-span.lo)).point.x;
                prop_assert!(q.distance(at(u))<=tol);
            }
        }
    }
}

#[test]
fn both_limits_inside_a_vertex_ball_do_not_authorize_an_excursion() -> Result<()> {
    let p = Precision::DEFAULT;
    let tol = p.linear() * 32.;
    let gap = 3. * tol;
    let surfaces = BTreeMap::from([(
        0,
        Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
    )]);
    let end = Point3::new(1., 0., 0.);
    let first = BCurve::new(
        1,
        vec![0., 0., 0.25, 0.5, 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(gap * 0.5, 2. * gap, 0.),
            Point3::new(gap, 0., 0.),
            end,
        ],
        None,
    )?;
    let mut sides = open_pair(Frame::WORLD, [first, segment(gap, 1.)?]);
    let before = sides.each_ref().map(|s| s.uv.clone());
    let balls = [(Point3::new(gap * 0.5, 0., 0.), gap), (end, tol)];
    assert!(resolve_open(&mut sides, &surfaces, balls, tol, &p).is_err());
    assert_eq!(sides.each_ref().map(|s| s.uv.clone()), before);
    Ok(())
}
