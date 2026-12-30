use super::*;
use proptest::prelude::*;

#[test]
fn oblique_plane_and_reversed_section_keep_the_same_spatial_branch() -> Result<()> {
    use gensolid_math::Frame;
    let p = Precision::DEFAULT;
    let s = NormalOffset::swept(parabola()?, Vec3::Z, 0.125, &p)?;
    let f = Frame::from_axis(Point3::new(0., 0., 1.), Vec3::Z + Vec3::X, &p)?;
    let plane = crate::Plane::new(f);
    let a = OffsetSection::new(&s, plane, [0.25, 0.75], &p)?;
    let b = OffsetSection::new(&s, plane, [0.75, 0.25], &p)?;
    for i in 0..=32 {
        let u = 0.25 + f64::from(i) / 64.;
        let (x, y) = (a.eval(u), b.eval(-u));
        assert!(x.point.distance(y.point) < p.solver());
        assert!((x.d1 + y.d1).length() < p.solver());
        assert!((x.point - f.origin()).dot(f.z()).abs() < p.solver());
        assert!(x.d1.dot(f.z()).abs() < p.solver());
        assert!(s.project(x.point, &p)?.distance < p.linear());
    }
    let parallel = crate::Plane::new(Frame::from_axis(Point3::ORIGIN, Vec3::X, &p)?);
    assert!(OffsetSection::new(&s, parallel, [0., 1.], &p).is_err());
    assert!(OffsetSection::new(&s, plane, [-1., 1.], &p).is_err());
    Ok(())
}

fn parabola() -> Result<BCurve> {
    // (t, t², 0) has radius of curvature 1/2 at the origin.
    BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(0.5, 0., 0.),
            Point3::new(1., 1., 0.),
        ],
        None,
    )
}

#[test]
fn focal_loss_degenerate_generators_and_normal_jumps_fail_closed() -> Result<()> {
    let p = Precision::DEFAULT;
    for d in [-0.5, -0.75] {
        assert!(NormalOffset::swept(parabola()?, Vec3::Z, d, &p).is_err());
    }
    assert!(NormalOffset::swept(parabola()?, Vec3::X, 0.25, &p).is_err());
    let kink = BCurve::new(
        1,
        vec![0., 0., 0.5, 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(1., 0., 0.),
            Point3::new(1., 1., 0.),
        ],
        None,
    )?;
    assert!(NormalOffset::swept(kink, Vec3::Z, 0.25, &p).is_err());
    Ok(())
}

#[test]
fn tensor_offset_and_extrusion_have_the_same_normals_and_jets() -> Result<()> {
    let p = Precision::DEFAULT;
    let c = parabola()?;
    let points = c.points().iter().flat_map(|q| [*q, *q + Vec3::Z]).collect();
    let base = BSurface::new(
        2,
        1,
        c.knots().to_vec(),
        vec![0., 0., 1., 1.],
        3,
        2,
        points,
        None,
    )?;
    let patch = NormalOffset::new(base, 0.125, &p)?;
    let extruded = NormalOffset::swept(c, Vec3::Z, 0.125, &p)?;
    for v in [0., 0.5, 1.] {
        for i in 0..=12 {
            let u = f64::from(i) / 12.;
            let a = patch.eval(u, v);
            let b = extruded.eval(u, v);
            assert!(a.point.distance(b.point) < p.solver());
            assert!((a.du - b.du).length() < p.solver() && (a.dv - b.dv).length() < p.solver());
            assert!(b.du.length() <= extruded.derivative_bounds()[0]);
            assert!(a.dv.length() <= patch.derivative_bounds()[1]);
        }
    }
    let q = patch.eval(0.3, 0.6).point;
    assert!(patch.project(q, &p)?.distance < p.linear());
    Ok(())
}

#[test]
fn rational_quarter_cylinder_offset_keeps_the_signed_side() -> Result<()> {
    let p = Precision::DEFAULT;
    let c = BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![
            Point3::new(1., 0., 0.),
            Point3::new(1., 1., 0.),
            Point3::new(0., 1., 0.),
        ],
        Some(vec![1., std::f64::consts::FRAC_1_SQRT_2, 1.]),
    )?;
    for d in [-0.125, 0.125] {
        let s = NormalOffset::swept(c.clone(), Vec3::Z, d, &p)?;
        for j in 0..=16 {
            let u = f64::from(j) / 16.;
            let a = s.eval(u, 0.);
            let b = c.eval(u);
            assert!((a.point.to_vec() - b.point.to_vec() * (1. + d)).length() < p.solver());
            assert!((a.du - b.d1 * (1. + d)).length() < p.solver());
        }
    }
    Ok(())
}

#[test]
fn rational_quarter_arcs_have_continuous_normals_across_periodic_seam() -> Result<()> {
    let p = Precision::DEFAULT;
    let points = [
        (1., 0.),
        (1., 1.),
        (0., 1.),
        (-1., 1.),
        (-1., 0.),
        (-1., -1.),
        (0., -1.),
        (1., -1.),
        (1., 0.),
    ]
    .map(|(x, y)| Point3::new(x, y, 0.));
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let c = BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.],
        points.into(),
        Some(vec![1., w, 1., w, 1., w, 1., w, 1.]),
    )?
    .into_periodic(&p)?;
    let patch = BSurface::new(
        2,
        1,
        c.knots().to_vec(),
        vec![0., 0., 1., 1.],
        9,
        2,
        points.into_iter().flat_map(|x| [x, x + Vec3::Z]).collect(),
        c.weights()
            .map(|w| w.iter().flat_map(|&x| [x, x]).collect()),
    )?
    .with_periods(true, false, &p)?;
    let sheet = NormalOffset::new(patch, 0.125, &p)?;
    let cut = crate::Plane::new(gensolid_math::Frame::from_axis(
        Point3::new(0., 0., 0.5),
        Vec3::Z,
        &p,
    )?);
    let chart = [3., 0., 1., 2., 3.].map(|t| sheet.eval(t, 0.5).point);
    let section = OffsetSection::patch_plane(&sheet, cut, -1., &chart, &p)?;
    assert!(section.range().periodic);
    assert!((section.range().hi - section.range().lo - 4.).abs() < p.solver());
    let twice: Vec<_> = chart.into_iter().chain(chart.into_iter().skip(1)).collect();
    assert!(OffsetSection::patch_plane(&sheet, cut, -1., &twice, &p).is_err());
    let s = NormalOffset::swept(c, Vec3::Z, 0.125, &p)?;
    for i in -16..=48 {
        let u = f64::from(i) / 8.;
        let a = s.eval(u, 0.);
        assert!((a.point.to_vec().length() - 1.125).abs() < p.solver());
        assert!(a.point.distance(s.eval(u + 4., 0.).point) < p.solver());
        assert!(a.du.length() <= s.derivative_bounds()[0]);
    }
    // Equal endpoints alone are insufficient for a periodic offset.
    let corner = BCurve::new(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::ORIGIN,
        ],
        None,
    )?
    .into_periodic(&p)?;
    assert!(NormalOffset::swept(corner, Vec3::Z, 0.125, &p).is_err());
    Ok(())
}

#[test]
fn whole_join_must_agree_even_between_matching_endpoint_normals() -> Result<()> {
    let p = Precision::DEFAULT;
    let patch = |end: f64, lift: f64| {
        let points = [0., 1., end]
            .into_iter()
            .enumerate()
            .flat_map(|(i, x)| {
                [0., 0.5, 1.]
                    .into_iter()
                    .enumerate()
                    .map(move |(j, y)| Point3::new(x, y, if i == 2 && j == 1 { lift } else { 0. }))
            })
            .collect();
        BSurface::new(
            1,
            2,
            vec![0., 0., 1., 2., 2.],
            vec![0., 0., 0., 1., 1., 1.],
            3,
            3,
            points,
            None,
        )
    };
    let s = NormalOffset::new(patch(3., 0.)?, 0.125, &p)?;
    assert!(s.eval(1., 0.5).point.distance(Point3::new(1., 0.5, 0.125)) < p.solver());
    assert!(NormalOffset::new(patch(3., 0.25)?, 0.125, &p).is_err());
    assert!(NormalOffset::new(patch(0., 0.)?, 0.125, &p).is_err());
    Ok(())
}

proptest! {
    #[test]
    fn signed_sweep_offset_has_analytic_first_derivative(u in 0f64..1.,v in -3f64..3.,d in 0.01f64..0.4){
        let p=Precision::DEFAULT;
        let surface=NormalOffset::swept(parabola()?,Vec3::Z,d,&p)?;
        let a=surface.eval(u,v);
        let r=(1.+4.*u*u).sqrt();
        let expected=Point3::new(u+2.*d*u/r,u*u-d/r,v);
        prop_assert!(a.point.distance(expected)<p.solver());
        let du=Vec3::new(1.,2.*u,0.)*(1.+2.*d/(r*r*r));
        prop_assert!((du-a.du).length()<p.solver());
        prop_assert!((Vec3::Z-a.dv).length()<p.solver());
        prop_assert!(surface.project(expected,&p)?.distance<p.linear());
    }
}

#[test]
fn transverse_patch_plane_and_varying_blend_angle_are_geometric() -> Result<()> {
    use gensolid_math::Frame;
    let p = Precision::DEFAULT;
    let patch = BSurface::new(
        1,
        1,
        vec![0., 0., 1., 1.],
        vec![0., 0., 1., 1.],
        2,
        2,
        vec![
            Point3::ORIGIN,
            Point3::new(0., 0., 1.),
            Point3::new(1., 0., 0.),
            Point3::new(1., 0.5, 1.),
        ],
        None,
    )?;
    let s = NormalOffset::new(patch, 0.125, &p)?;
    let plane = |z| Frame::from_axis(Point3::new(0., 0., z), Vec3::Z, &p).map(crate::Plane::new);
    let chart = [0., 0.5, 1.].map(|u| {
        let (mut a, mut b) = (0f64, 1.);
        for _ in 0..f64::MANTISSA_DIGITS {
            let v = a.midpoint(b);
            if s.eval(u, v).point.z < 0.5 {
                a = v;
            } else {
                b = v;
            }
        }
        s.eval(u, a.midpoint(b)).point
    });
    let section = OffsetSection::patch_plane(&s, plane(0.5)?, -1., &chart, &p)?;
    let ball = crate::RollingBall::on_sweep(&section, plane(0.375)?, 0.125, 0.125, true, &p)?;
    for i in 0..=16 {
        let t = section.range().lo + (section.range().hi - section.range().lo) * f64::from(i) / 16.;
        let c = section.eval(t);
        assert!((c.point.z - 0.5).abs() < p.solver());
        assert!(c.d1.z.abs() < p.solver());
        let b = ball.eval(t, 0.);
        assert!((b.point.y - 0.5 * b.point.x * b.point.z).abs() < p.solver());
        assert!((ball.eval(t, 1.).point.z - 0.375).abs() < p.solver());
        for v in [0., 0.5, 1.] {
            let b = ball.eval(t, v);
            let radial = b.point - c.point;
            assert!((radial.length() - 0.125).abs() < p.solver());
            assert!(radial.dot(b.du).abs() < p.solver());
            assert!(radial.dot(b.dv).abs() < p.solver());
        }
    }
    assert!(OffsetSection::patch_plane(&s, plane(0.5)?, 1., &chart, &p).is_err());
    let mut wrong = chart;
    wrong[1] = chart[1] + Vec3::Y;
    assert!(OffsetSection::patch_plane(&s, plane(0.5)?, -1., &wrong, &p).is_err());
    Ok(())
}
