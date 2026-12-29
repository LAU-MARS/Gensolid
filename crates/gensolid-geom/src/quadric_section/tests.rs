use super::*;
use crate::{Cone, Sphere, Torus};
use proptest::prelude::*;
use std::f64::consts::{FRAC_PI_4, PI};

const P: Precision = Precision::DEFAULT;

fn check(c: Cylinder, b: Surface, seed: Point3, t: f64, reverse: bool) -> Result<()> {
    let a = Surface::Cylinder(c);
    let section = QuadricSection::new(c, &b, seed, reverse, &P)?;
    let mut geom = crate::GeomStore::new();
    let ids = [geom.add_surface(a.clone())?, geom.add_surface(b.clone())?];
    for u in [0., t, PI, PI * 0.5, PI * 1.5, section.parameter(seed)] {
        let d = section.eval(u);
        assert!(d.d1.length() > P.solver());
        let inverse = section.parameter(d.point);
        assert!(section.eval(inverse).point.distance(d.point) < P.solver());
        let tangent = d.d1.normalized(P.solver()).unwrap();
        for id in ids {
            let proj = geom.project_to_surface(id, d.point, &P)?;
            assert!(proj.distance < P.solver());
            let n = geom.eval_surface(id, proj.u, proj.v)?.normal(&P).unwrap();
            assert!(n.dot(tangent).abs() < P.solver());
        }
    }
    let normals = ids.map(|id| {
        let p = geom.project_to_surface(id, seed, &P).unwrap();
        geom.eval_surface(id, p.u, p.v).unwrap().normal(&P).unwrap()
    });
    let tangent = normals[0].cross(normals[1]);
    assert_eq!(
        section
            .eval(section.parameter(seed))
            .d1
            .dot(tangent)
            .is_sign_negative(),
        reverse
    );
    Ok(())
}

proptest! {
    #[test]
    fn support_equations_tangents_and_turns_hold_in_moving_frames(
        azimuth in 0.0..TAU,
        tilt in 0.0..TAU,
        translation in prop::array::uniform3(-1.0..1.0),
        r in 0.02f64..2.,
        t in -TAU..TAU,
        reverse in any::<bool>(),
    ){
        let (s,c)=azimuth.sin_cos();
        let (v,w)=tilt.sin_cos();
        let [x,y,z]=translation;
        let frame=Frame::new(Point3::new(x,y,z),Vec3::new(c*v,s*v,w),Vec3::new(-s,c,0.),&P)?;
        let (origin,x,y,z)=(frame.origin(),frame.x(),frame.y(),frame.z());
        let cylinder=Cylinder::new(frame,r,&P)?;
        let parallel=Frame::from_axis(origin-x*(2.*r),z,&P)?;
        for size in [1.8*r,4.*r]{
            let sphere=Surface::Sphere(Sphere::new(parallel,size,&P)?);
            check(cylinder,sphere,origin-x*r+z*((size-r)*(size+r)).sqrt(),t,reverse)?;
        }
        let cone=Surface::Cone(Cone::new(parallel,r,FRAC_PI_4,&P)?);
        check(cylinder,cone,origin+y*r+z*((5f64.sqrt()-1.)*r),t,reverse)?;
        let ortho=Frame::from_axis(origin,y,&P)?;
        let cone=Surface::Cone(Cone::new(ortho,r*0.8,FRAC_PI_4,&P)?);
        check(cylinder,cone,origin+y*r+z*(1.8*r),t,reverse)?;
        for axis in [y+z*0.25,z+y*0.25]{
            let dir=axis.normalized(P.angular()).unwrap();
            let seed=origin+y*r+z*(1.25*r);
            let cone=Surface::Cone(Cone::new(Frame::from_axis(seed-dir*r-x*r,dir,&P)?,0.,FRAC_PI_4,&P)?);
            check(cylinder,cone,seed,t,reverse)?;
        }
        for a in [0.6*r,r,2.*r] {
            let main=4.*r;
            let torus=Surface::Torus(Torus::new(Frame::from_axis(origin-x*main,z,&P)?,main,a,&P)?);
            let delta=r*17f64.sqrt()-main;
            check(cylinder,torus,origin+y*r+z*((a-delta)*(a+delta)).sqrt(),t,reverse)?;
        }
        for (a,shift) in [(r,0.),(0.5*r,0.),(2.*r,0.),(r,0.5*r),(r,-0.5*r)]{
            let major=5.*r;
            let torus=Surface::Torus(Torus::new(Frame::from_axis(origin-y*shift,y,&P)?,major,a,&P)?);
            let rho=major+((a-shift)*(a+shift)).sqrt();
            check(cylinder,torus,origin+x*r+z*((rho-r)*(rho+r)).sqrt(),t,reverse)?;
        }
    }
}

#[test]
fn wrong_seed_singular_contacts_and_coincident_axes_fail() -> Result<()> {
    let c = Cylinder::new(Frame::WORLD, 1., &P)?;
    let f = Frame::from_axis(Point3::new(-2., 0., 0.), Vec3::Z, &P)?;
    let s = Surface::Sphere(Sphere::new(f, 3., &P)?);
    assert!(QuadricSection::new(c, &s, Point3::new(1., 0., 0.), false, &P).is_err());
    assert!(QuadricSection::new(c, &s, Point3::ORIGIN, false, &P).is_err());
    let s = Surface::Sphere(Sphere::new(Frame::WORLD, 2., &P)?);
    assert!(QuadricSection::new(c, &s, Point3::new(1., 0., 3f64.sqrt()), false, &P).is_err());
    for offset in [0., P.default_local()] {
        let f = Frame::from_axis(Point3::new(0., offset, 0.), Vec3::Y, &P)?;
        let s = Surface::Torus(Torus::new(f, 3., 1., &P)?);
        assert!(QuadricSection::new(c, &s, Point3::new(0., 1., 3.), false, &P).is_err());
    }
    Ok(())
}
