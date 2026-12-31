//! Offset intersections are evaluated on the actual displaced sheets.
use gensolid_core::{Precision, Result};
use gensolid_geom::{BSurface, Cylinder, NormalOffset, PatchSection};
use gensolid_math::{Frame, Point3, Vec3};
use proptest::prelude::*;

const P: Precision = Precision::DEFAULT;

fn plane(q: Point3, u: Vec3, v: Vec3, distance: f64) -> Result<NormalOffset> {
    let knots = vec![0., 0., 1., 1.];
    let s = BSurface::new(
        1,
        1,
        knots.clone(),
        knots,
        2,
        2,
        vec![q, q + v, q + u, q + u + v],
        None,
    )?;
    NormalOffset::new(s, distance, &P)
}

#[test]
fn paired_sheets_reject_nonisolated_and_reversing_paths() -> Result<()> {
    let a = plane(Point3::ORIGIN, Vec3::X, Vec3::Y, 0.25)?;
    let b = plane(Point3::ORIGIN + Vec3::Z, Vec3::X, -Vec3::Z, 0.5)?;
    let samples = [0.1, 0.4, 0.8].map(|u| [u, 0.5, u, 0.75]);
    let line = PatchSection::between_offsets(&a, &b, &samples, &P)?;
    let d = line.eval(0.6);
    assert!(d.point.distance(Point3::new(0.6, 0.5, 0.25)) < P.solver());
    assert!((d.d1 - Vec3::X).length() < P.angular());
    let both = [0.1, 0.4, 0.8].map(|u| [u, 0.5, u, 0.5]);
    assert!(PatchSection::between_offsets(&a, &a, &both, &P).is_err());
    let reversed = [samples[0], samples[2], samples[1]];
    assert!(PatchSection::between_offsets(&a, &b, &reversed, &P).is_err());
    Ok(())
}

#[test]
fn tangency_is_not_a_transverse_cylindrical_section() -> Result<()> {
    let sheet = plane(Point3::new(0.75, -0.5, 0.), Vec3::Y, Vec3::Z, 0.25)?;
    let cylinder = Cylinder::new(Frame::WORLD, 1., &P)?;
    let chart = [[0.5, 0.1], [0.5, 0.9]];
    assert!(PatchSection::offset_cylinder(&sheet, cylinder, &chart, &P).is_err());
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(12))]
    #[test]
    fn cylindrical_cut_keeps_the_oriented_arc(
        origin in prop::array::uniform3(-1f64..1.),
        axis in prop::array::uniform3(0.1f64..1.),
        radius in 0.1f64..3.,
        reverse in any::<bool>(),
        fraction in 0f64..1.,
    ) {
        let [x,y,z] = origin;
        let [a,b,c] = axis;
        let f = Frame::from_axis(Point3::new(x,y,z), Vec3::new(a,b,c), &P)?;
        let sheet = plane(f.origin(), f.x()*radius, f.y()*radius, radius*0.25)?;
        let cylinder = Cylinder::new(f, radius, &P)?;
        let mut chart = [0.2f64, 0.5, 0.8].map(|x| [x,(1.-x*x).sqrt()]);
        if reverse {
            chart.reverse();
        }
        let curve = PatchSection::offset_cylinder(&sheet, cylinder, &chart, &P)?;
        let d = curve.eval(0.2 + fraction * 0.6);
        let q = f.to_local(d.point);
        prop_assert!((q.z-radius*0.25).abs() < P.solver());
        prop_assert!((q.x.hypot(q.y)-radius).abs() < P.solver());
        prop_assert_eq!(d.d1.dot(f.x()).is_sign_negative(), reverse);
    }
}
