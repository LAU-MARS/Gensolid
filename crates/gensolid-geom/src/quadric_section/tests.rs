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

proptest! {
    #[test]
    fn parallel_spindle_sections_keep_the_signed_sheet(
        azimuth in 0.0..TAU,
        tilt in 0.0..TAU,
        translation in prop::array::uniform3(-1.0..1.0),
        scale in 0.02f64..2.,
        t in -TAU..TAU,
        anti in any::<bool>(),
        lower in any::<bool>(),
        reverse in any::<bool>(),
    ) {
        let (s,c) = azimuth.sin_cos();
        let (v,w) = tilt.sin_cos();
        let [x,y,z] = translation;
        let origin = Point3::new(x,y,z);
        let frame = Frame::new(origin,Vec3::new(c*v,s*v,w),Vec3::new(-s,c,0.),&P)?;
        let axis = if anti { -frame.z() } else { frame.z() };
        // Two complete height graphs and three ovals. Both apple
        // examples traverse rho = minor - major without a turn.
        for (d,r,major,minor) in [
            (1.,0.75,0.5,1.5),
            (0.75,0.25,-0.5,2.),
            (2.5,2.,0.5,1.5),
            (1.5,0.5,-0.5,2.),
            (0.5,1.75,1.,1.),
        ] {
            let (d,r,major,minor) = (d*scale,r*scale,major*scale,minor*scale);
            let f = Frame::new(origin+frame.x()*d,axis,frame.x(),&P)?;
            let cylinder = Cylinder::new(f,r,&P)?;
            let spindle = Surface::Spindle(crate::Spindle::new(frame,major,minor,&P)?);
            let rho = (d-r).abs();
            let h = ((minor+major-rho)*(minor-major+rho)).sqrt();
            let height = if lower { -h } else { h };
            let seed = origin+frame.x()*(d-r)+axis*height;
            check(cylinder,spindle,seed,t,reverse)?;
        }
    }
}

#[test]
fn spindle_rejects_polar_grazing_and_opposite_sheet_sections() -> Result<()> {
    let apple = Surface::Spindle(crate::Spindle::new(Frame::WORLD, 0.5, 1.5, &P)?);
    let cylinder = |d| -> Result<Cylinder> {
        let f = Frame::from_axis(Point3::new(d, 0., 0.), Vec3::Z, &P)?;
        Cylinder::new(f, 0.5, &P)
    };
    // Use a regular witness away from the unresolved contact. A local
    // Newton solution cannot certify the rest of the component.
    for gap in [0., P.default_local()] {
        let z = (2.25 - (0.5 + gap).powi(2)).sqrt();
        let seed = Point3::new(1. + gap, 0., z);
        for d in [0.5 + gap, 1.5 + gap] {
            assert!(QuadricSection::new(cylinder(d)?, &apple, seed, false, &P).is_err());
        }
    }
    let touch = Point3::new(2., 0., 0.);
    assert!(QuadricSection::new(cylinder(2.5)?, &apple, touch, false, &P).is_err());
    let lemon = Surface::Spindle(crate::Spindle::new(Frame::WORLD, -0.5, 1.5, &P)?);
    let wrong = Point3::new(0.5, 0., 1.25f64.sqrt());
    assert!(QuadricSection::new(cylinder(1.)?, &apple, wrong, false, &P).is_err());
    assert!(QuadricSection::new(cylinder(1.)?, &lemon, wrong, false, &P).is_ok());
    Ok(())
}

#[test]
fn narrow_spindle_oval_preserves_both_turn_radii() -> Result<()> {
    let d = 256.;
    let near = 2_f64.powi(-26);
    let outer = 10.01 * 2_f64.powi(-18);
    let frame = Frame::from_axis(Point3::new(d, 0., 0.), Vec3::Z, &P)?;
    let cylinder = Cylinder::new(frame, d - near, &P)?;
    let support = Surface::Spindle(crate::Spindle::new(
        Frame::WORLD,
        outer * 0.5,
        outer * 0.5,
        &P,
    )?);
    let seed = Point3::new(near, 0., (near * (outer - near)).sqrt());
    let section = QuadricSection::new(cylinder, &support, seed, false, &P)?;
    for t in [0., PI] {
        let turn = section.eval(t);
        assert!(turn.point.z.abs() < P.solver());
        assert!((turn.point.x.hypot(turn.point.y) - outer).abs() < P.solver());
        assert!(turn.d1.length() > P.solver());
    }
    Ok(())
}
