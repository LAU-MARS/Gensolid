//! Single-sided line profiles keep their native length coordinate.
use gensolid_core::{Precision, Result};
use gensolid_geom::{Curve, GeomStore, Line, Ray, Spun, Surface};
use gensolid_math::{Frame, Point3, Vec3};
use proptest::prelude::*;

fn check_profile(f: Frame, end: f64, increasing: bool, distance: f64, angle: f64) -> Result<()> {
    let p = Precision::DEFAULT;
    let d = (f.x() + f.z()) / 2_f64.sqrt();
    let line = Line::new(f.origin() - d * end, d, &p)?;
    let ray = Ray::new(line, end, increasing)?;
    let t = end + ray.direction() * distance;
    let opposite = line.eval(end - ray.direction() * distance).point;
    let mut g = GeomStore::new();
    let id = g.add_curve(Curve::Ray(ray))?;
    let spin = g.add_surface(Surface::Spun(Spun::new(id, f.origin(), f.z(), &p)?))?;
    assert_eq!(g.surface_ranges(spin)?.0, ray.range());
    assert!(
        g.project_to_curve(id, opposite, &p)?
            .point
            .distance(f.origin())
            < p.solver()
    );
    assert!(g.project_to_surface(spin, opposite, &p)?.distance > distance * 0.5);
    let q = g.eval_surface(spin, t, angle)?;
    let projection = g.project_to_surface(spin, q.point, &p)?;
    assert!(projection.distance < p.linear());
    assert!((projection.u - t).abs() < p.linear());
    assert!(q.normal(&p).is_some());
    assert!(g.eval_surface(spin, end, angle)?.point.distance(f.origin()) < p.solver());
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]
    #[test]
    fn spinning_a_ray_keeps_only_one_nappe(
        x in -2_f64..2., y in -2_f64..2.,
        t in -750_f64..750., increasing in any::<bool>(),
        angle in -std::f64::consts::PI..std::f64::consts::PI,
        distance in 0.001_f64..4.,
    ) {
        let f = Frame::from_axis(Point3::new(x,y,3.),Vec3::new(y,x,1.),&Precision::DEFAULT)?;
        check_profile(f,t,increasing,distance,angle)?;
    }
}

#[test]
fn nonfinite_ray_limit_is_rejected() -> Result<()> {
    let p = Precision::DEFAULT;
    let line = Line::new(Point3::ORIGIN, Vec3::X, &p)?;
    assert!(Ray::new(line, f64::INFINITY, true).is_err());
    assert!(Ray::new(line, f64::NAN, false).is_err());
    Ok(())
}
