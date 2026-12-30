//! Transverse spline/spline sections use both equations, including
//! between XT witnesses. Exercise the ordinary and rational jets.
use gensolid_core::{Precision, Result};
use gensolid_geom::{BSurface, PatchSection};
use gensolid_math::{Frame, Point3, Vec3};
use proptest::prelude::*;
use std::f64::consts::TAU;
const P: Precision = Precision::DEFAULT;

fn supports(f: Frame, scale: f64, middle: f64) -> Result<[BSurface; 2]> {
    let mut a = Vec::new();
    let mut b = Vec::new();
    for x in [0., 1.] {
        for (u, y) in [(0., 0.25), (0.5, middle), (1., 0.75)] {
            a.push(f.to_world(Vec3::new(x, u, 0.) * scale));
            b.push(f.to_world(Vec3::new(u, y, x - 0.5) * scale));
        }
    }
    let patch = |net| {
        BSurface::new(
            1,
            2,
            vec![0., 0., 1., 1.],
            vec![0., 0., 0., 1., 1., 1.],
            2,
            3,
            net,
            None,
        )
    };
    Ok([patch(a)?, patch(b)?])
}
const ENDS: [[f64; 4]; 2] = [[0., 0.25, 0.5, 0.], [1., 0.75, 0.5, 1.]];

#[test]
fn almost_parallel_sheets_cannot_hide_a_transverse_excursion() -> Result<()> {
    let scale = P.linear() / 10.;
    let peak = P.linear().sqrt();
    let mut a = Vec::new();
    let mut b = Vec::new();
    for u in [-1., 1.] {
        for x in [-1., 0., 1.] {
            a.push(Point3::new(x, u, 0.));
        }
        for (i, x) in [-1., -15. / 32., 1. / 16., 1. / 8., 3. / 16., 19. / 32., 1.]
            .into_iter()
            .enumerate()
        {
            let f = if i == 3 { 2. * peak } else { 0. };
            b.push(Point3::new(x, u, scale * (u - f)));
        }
    }
    let k = vec![-1., -1., 1., 1.];
    let a = BSurface::new(
        1,
        2,
        k.clone(),
        vec![-1., -1., -1., 1., 1., 1.],
        2,
        3,
        a,
        None,
    )?;
    let b = BSurface::new(
        1,
        2,
        k,
        vec![
            -1.,
            -1.,
            -1.,
            1. / 16.,
            1. / 16.,
            3. / 16.,
            3. / 16.,
            1.,
            1.,
            1.,
        ],
        2,
        7,
        b,
        None,
    )?;
    let w = [-0.25, 0.25].map(|t| [0., t, 0., t]);
    if let Ok(section) = PatchSection::between(&a, &b, &w, &P) {
        let q = section.eval(section.parameter(0., 0.125));
        assert!(q.point.distance(Point3::new(0.125, peak, 0.)) < P.solver());
    }
    Ok(())
}

#[test]
fn rejects_crossings_outside_either_domain_and_singular_pairs() -> Result<()> {
    let [a, b] = supports(Frame::WORLD, 1., 3.)?;
    assert!(PatchSection::between(&a, &b, &ENDS, &P).is_err());
    let [a, b] = supports(Frame::WORLD, 1., 0.25)?;
    assert!(
        PatchSection::between(&a, &a, &[[0., 0.25, 0., 0.25], [1., 0.75, 1., 0.75]], &P).is_err()
    );
    let mut q = ENDS;
    q[0][2] += P.linear() * 4.;
    assert!(PatchSection::between(&a, &b, &q, &P).is_err());
    assert!(
        PatchSection::between(
            &a,
            &b,
            &[
                ENDS[0],
                [0.8, 0.57, 0.5, 0.8],
                [0.4, 0.33, 0.5, 0.4],
                ENDS[1]
            ],
            &P
        )
        .is_err()
    );
    Ok(())
}

#[test]
fn rational_quadratic_intersection_has_unit_radius_and_matching_tangent() -> Result<()> {
    let [a, _] = supports(Frame::WORLD, 1., 0.25)?;
    let mut net = Vec::new();
    for z in [-1., 1.] {
        for (x, y) in [(0., 1.), (1., 1.), (1., 0.)] {
            net.push(Point3::new(x, y, z));
        }
    }
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let b = BSurface::new(
        1,
        2,
        vec![0., 0., 1., 1.],
        vec![0., 0., 0., 1., 1., 1.],
        2,
        3,
        net,
        Some(vec![1., w, 1., 1., w, 1.]),
    )?;
    let locations = [0.25, 0.5, 0.75].map(|v| {
        let q = b.eval(0.5, v).point;
        [q.x, q.y, 0.5, v]
    });
    let arc = PatchSection::between(&a, &b, &locations, &P)?;
    let r = arc.range();
    for i in 0..=40 {
        let d = arc.eval(r.lo + (r.hi - r.lo) * f64::from(i) / 40.);
        let q = d.point.to_vec();
        assert!((q.length() - 1.).abs() < P.solver());
        assert!(q.dot(d.d1).abs() < P.solver());
    }
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]
    #[test]
    fn transverse_graph_derivative_in_random_frames(
        az in 0.0..TAU, el in 0.0..TAU, xyz in prop::array::uniform3(-1.0..1.0),
        scale in 0.01..2.0,t in 0.1..0.9,reverse in any::<bool>()
    ){
        let (s,c)=az.sin_cos();let (a,b)=el.sin_cos();
        let [x,y,z]=xyz;
        let frame=Frame::new(Point3::new(x,y,z),Vec3::new(a*c,a*s,b),Vec3::new(-s,c,0.),&P)?;
        let [a,b]=supports(frame,scale,0.25)?;
        let mut ends=ENDS;
        if reverse{ends.reverse()}
        let curve=PatchSection::between(&a,&b,&ends,&P)?;
        let r=curve.range();
        let d=curve.eval(t);
        let x=if reverse {r.lo+(r.hi-t)}else{t};
        let q=frame.to_world(Vec3::new(x,0.25+0.5*x*x,0.)*scale);
        let tangent=(frame.x()+frame.y()*x)*if reverse{-scale}else{scale};
        prop_assert!(d.point.distance(q)<P.solver());
        prop_assert!((d.d1-tangent).length()<P.solver());
    }
}
