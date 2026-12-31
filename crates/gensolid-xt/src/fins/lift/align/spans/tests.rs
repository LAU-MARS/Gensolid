use super::super::{Side, Support, resolve};
use gensolid_core::{Precision, Result};
use gensolid_geom::{BCurve, Plane, Surface};
use gensolid_math::{Frame, Point3};
use std::collections::BTreeMap;

// A triangular speed change strictly between the first two uniform
// probes. Both full curves have the same limits; only the second case
// has a transverse excursion that no change of parameter can correct.
#[test]
fn hidden_speed_change_preserves_the_trace_but_a_transverse_peak_fails() -> Result<()> {
    let p = Precision::DEFAULT;
    let tol = p.linear() * 128.;
    let surfaces = BTreeMap::from([(
        0,
        Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
    )]);
    let h = 1. / 4096.;
    let peak = 5. / 16. + 2. * h;
    let a = Point3::ORIGIN;
    let b = Point3::new(1., 0., 0.);
    for (gap, valid) in [(0., true), (3. * tol, false)] {
        let mut sides = [
            Side {
                id: 0,
                surface: 0,
                endpoints: [a, b],
                uv: BCurve::new(1, vec![0., 0., 1., 1.], vec![a, b], None)?,
            },
            Side {
                id: 1,
                surface: 0,
                endpoints: [a, b],
                uv: BCurve::new(
                    1,
                    vec![0., 0., peak - h, peak, peak + h, 1., 1.],
                    vec![
                        a,
                        Point3::new(peak - h, 0., 0.),
                        Point3::new(peak + h * 0.5, gap, 0.),
                        Point3::new(peak + h, 0., 0.),
                        b,
                    ],
                    None,
                )?,
            },
        ];
        let result = resolve(&mut sides, &surfaces, false, tol, &p);
        if !valid {
            assert!(result.is_err());
            continue;
        }
        let (curve, r) = result?;
        for i in 0..=128 {
            let f = peak - h + h * f64::from(i) / 64.;
            let q = curve.eval(r.lo + (r.hi - r.lo) * f).point;
            for side in &sides {
                let domain = side.uv.range();
                assert!(
                    q.distance(side.uv.eval(domain.lo + (domain.hi - domain.lo) * f).point) <= tol
                );
            }
        }
    }
    Ok(())
}
