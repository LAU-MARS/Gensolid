#![allow(clippy::unwrap_used)]
use super::lift::{Support, carrier};
use super::*;
use gensolid_geom::{Cylinder, Plane, Surface};
use gensolid_math::Frame;
use proptest::prelude::*;

fn segment(a: Point3, b: Point3) -> Result<BCurve> {
    BCurve::new(1, vec![0., 0., 1., 1.], vec![a, b], None)
}

#[test]
fn an_outside_control_point_does_not_put_the_uv_trace_outside_a_patch() -> Result<()> {
    let p = Precision::DEFAULT;
    let patch = gensolid_geom::BSurface::new(
        1,
        1,
        vec![0., 0., 1., 1.],
        vec![0., 0., 1., 1.],
        2,
        2,
        vec![
            Point3::ORIGIN,
            Point3::new(0., 1., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(1., 1., 0.),
        ],
        None,
    )?;
    let surfaces = BTreeMap::from([
        (0, Support::Surface(Surface::BSurface(patch))),
        (
            1,
            Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
        ),
    ]);
    let endpoints = [Point3::new(0., 0.25, 0.), Point3::new(1., 0.25, 0.)];
    for y in [-0.125, -1.] {
        let original = BCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![endpoints[0], Point3::new(0.5, y, 0.), endpoints[1]],
            Some(vec![1., 0.5, 1.]),
        )?;
        let mut sides = [0, 1].map(|id| Side {
            id,
            surface: id,
            uv: original.clone(),
            endpoints,
        });
        let result = lift::align::resolve(&mut sides, &surfaces, false, p.linear() * 1024., &p);
        if y < -0.5 {
            // Both sides agree, but the trace itself leaves the patch.
            assert!(result.is_err());
            continue;
        }
        result?;
        assert!(sides[0].uv.points().iter().all(|q| q.y >= 0.));
        for i in 0..=128 {
            let t = f64::from(i) / 128.;
            assert!(sides[0].uv.eval(t).point.distance(original.eval(t).point) <= p.solver());
        }
    }
    Ok(())
}

#[test]
fn sweep_domain_rounding_is_measured_in_space() -> Result<()> {
    let p = Precision::DEFAULT;
    let profile = segment(Point3::ORIGIN, Point3::new(2., 0., 0.))?;
    let surfaces = BTreeMap::from([
        (0, Support::Sweep(Curve::BCurve(profile), Vec3::Y)),
        (
            1,
            Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
        ),
    ]);
    let endpoints = [Point3::ORIGIN, Point3::new(0., 1., 0.)];
    for offset in [p.solver() / 4., p.solver()] {
        let uv = segment(Point3::new(-offset, 0., 0.), Point3::new(-offset, 1., 0.))?;
        let mut sides = [
            Side {
                id: 0,
                surface: 0,
                uv,
                endpoints,
            },
            Side {
                id: 1,
                surface: 1,
                uv: segment(endpoints[0], endpoints[1])?,
                endpoints,
            },
        ];
        let result = lift::align::resolve(&mut sides, &surfaces, false, p.linear(), &p);
        if offset * 2. > p.solver() {
            assert!(result.is_err());
        } else {
            result?;
            assert_eq!(sides[0].uv.points(), endpoints);
        }
    }
    Ok(())
}

#[test]
fn a_shared_edge_must_fit_both_original_tubes_after_alignment() -> Result<()> {
    let p = Precision::DEFAULT;
    let tol = p.linear() * 128.;
    let a = Point3::ORIGIN;
    let b = Point3::new(1., 0., 0.);
    for gap in [tol * 1.5, tol * 2.125] {
        let offset = Vec3::Z * gap;
        let second = Frame::new(a + offset, Vec3::Z, Vec3::X, &p)?;
        let surfaces = BTreeMap::from([
            (
                0,
                Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
            ),
            (1, Support::Surface(Surface::Plane(Plane::new(second)))),
        ]);
        let mut sides = [
            Side {
                id: 0,
                surface: 0,
                uv: segment(a, b)?,
                endpoints: [a, b],
            },
            Side {
                id: 1,
                surface: 1,
                uv: BCurve::new(
                    1,
                    vec![0., 0., 0.25, 1., 1.],
                    vec![a, Point3::new(0.5, 0., 0.), b],
                    None,
                )?,
                endpoints: [a + offset, b + offset],
            },
        ];
        let result = lift::align::resolve(&mut sides, &surfaces, false, tol, &p);
        if gap > tol * 2. {
            assert!(result.is_err());
            continue;
        }
        let (curve, range) = result?;
        assert!(matches!(curve, Curve::PairedTrace(_)));
        assert_eq!(range, gensolid_geom::ParamRange::bounded(0., 1.));
        for k in 0..=64 {
            let t = f64::from(k) / 64.;
            let point = curve.eval(t).point;
            assert!((point.z - gap * 0.5).abs() <= p.solver());
            for side in &sides {
                let uv = side.uv.eval(t).point;
                let pos = if side.surface == 0 { uv } else { uv + offset };
                assert!(point.distance(pos) <= tol);
            }
        }
    }
    Ok(())
}

#[test]
fn an_interior_excursion_is_not_a_tolerant_carrier() -> Result<()> {
    let p = Precision::DEFAULT;
    let tol = p.linear() * 16.;
    let surfaces = BTreeMap::from([(
        0,
        Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
    )]);
    let a = Point3::ORIGIN;
    let b = Point3::new(1., 0., 0.);
    // The limits, midpoint and most of the span agree, but there is no
    // possible common tube at the peak, even after changing speed.
    let knots = vec![0., 0., 0.313, 0.314, 0.315, 1., 1.];
    let pts = vec![
        a,
        Point3::new(0.313, 0., 0.),
        Point3::new(0.314, tol * 3., 0.),
        Point3::new(0.315, 0., 0.),
        b,
    ];
    let mut sides = [
        Side {
            id: 0,
            surface: 0,
            uv: segment(a, b)?,
            endpoints: [a, b],
        },
        Side {
            id: 1,
            surface: 0,
            uv: BCurve::new(1, knots, pts, None)?,
            endpoints: [a, b],
        },
    ];
    assert!(lift::align::resolve(&mut sides, &surfaces, false, tol, &p).is_err());
    Ok(())
}

#[test]
fn a_fin_can_cross_the_crease_at_a_periodic_spline_seam() -> Result<()> {
    let p = Precision::DEFAULT;
    let tol = p.linear() * 64.;
    let poles = [(0., 0.), (1., 0.), (1., 1.), (0., 1.), (0., 0.)]
        .into_iter()
        .flat_map(|(x, y)| [0., 1.].map(|z| Point3::new(x, y, z)))
        .collect();
    let patch = gensolid_geom::BSurface::new(
        1,
        1,
        vec![0., 0., 0.25, 0.5, 0.75, 1., 1.],
        vec![0., 0., 1., 1.],
        5,
        2,
        poles,
        None,
    )?
    .with_periods(true, false, &p)?;
    let surfaces = BTreeMap::from([
        (0, Support::Surface(Surface::BSurface(patch))),
        (
            1,
            Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
        ),
    ]);
    let endpoints = [Point3::new(0., 0.5, 0.), Point3::new(0.5, 0., 0.)];
    let a = Side {
        id: 0,
        surface: 0,
        uv: segment(Point3::new(0.875, 0., 0.), Point3::new(1.125, 0., 0.))?,
        endpoints,
    };
    let b = |corner| -> Result<Side> {
        Ok(Side {
            id: 1,
            surface: 1,
            uv: BCurve::new(
                1,
                vec![0., 0., 0.5, 1., 1.],
                vec![endpoints[0], corner, endpoints[1]],
                None,
            )?,
            endpoints,
        })
    };
    let mut sides = [a, b(Point3::ORIGIN)?];
    let (curve, range) = carrier(&sides, &surfaces, false, tol, &p)?;
    for i in 0..=32 {
        let t = f64::from(i) / 32.;
        let expected = sides[1].uv.eval(t).point;
        assert!(
            curve
                .eval(range.lo + t * (range.hi - range.lo))
                .point
                .distance(expected)
                <= p.solver()
        );
    }
    sides[1] = b(Point3::new(tol * 4., tol * 4., 0.))?;
    assert!(carrier(&sides, &surfaces, false, tol, &p).is_err());
    Ok(())
}

#[test]
fn a_periodic_pcurve_can_be_split_across_a_closed_uv_seam() -> Result<()> {
    let p = Precision::DEFAULT;
    for weights in [None, Some(vec![1., 2., 3., 1.])] {
        let c = BCurve::new(
            2,
            vec![0., 0., 0., 0.5, 1., 1., 1.],
            vec![
                Point3::ORIGIN,
                Point3::new(1., 0., 0.),
                Point3::new(0., 1., 0.),
                Point3::ORIGIN,
            ],
            weights,
        )?
        .into_periodic(&p)?;
        let arc = restrict::parameter_curve(&c, [0.75, 1.25], &p)?;
        assert!(!arc.range().periodic);
        for i in 0..=64 {
            let t = 0.75 + f64::from(i) / 128.;
            assert!(arc.eval(t).point.distance(c.eval(t).point) <= p.solver());
        }
        assert!(restrict::parameter_curve(&c, [0.75, 2.25], &p).is_err());
    }
    Ok(())
}

#[test]
fn vertexless_uv_ring_requires_a_complete_verified_period() -> Result<()> {
    let p = Precision::DEFAULT;
    let c = BCurve::new(
        2,
        vec![0., 0., 0., 0.5, 1., 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::ORIGIN,
        ],
        None,
    )?
    .into_periodic(&p)?;
    let uv = restrict::parameter_curve(&c, [-1., 0.], &p)?;
    let partial = restrict::parameter_curve(&c, [0., 0.5], &p)?;
    assert!(uv.range().periodic);
    assert!(!partial.range().periodic);
    assert!(restrict::parameter_curve(&c, [0., 2.], &p).is_err());
    let surfaces = BTreeMap::from([(
        0,
        Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
    )]);
    let pair = |c: &BCurve| {
        [0, 1].map(|id| Side {
            id,
            surface: 0,
            uv: c.clone(),
            endpoints: [c.range().lo, c.range().hi].map(|t| c.eval(t).point),
        })
    };
    let (curve, r) = carrier(&pair(&uv), &surfaces, true, p.linear() * 4096., &p)?;
    assert!(r.periodic && curve.range().periodic);
    assert!(carrier(&pair(&partial), &surfaces, true, p.linear() * 4096., &p).is_err());
    Ok(())
}

#[test]
fn a_swept_offset_pcurve_keeps_the_normal_derivative_and_original_edge_tube() -> Result<()> {
    let p = Precision::DEFAULT;
    let tol = p.linear() * 2048.;
    // P(u,v) = (u, u², v).  Its unit normal is (2u,-1,0)/sqrt(1+4u²).
    let profile = BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(0.5, 0., 0.),
            Point3::new(1., 1., 0.),
        ],
        None,
    )?;
    let d = 0.03125;
    let offset = gensolid_geom::NormalOffset::swept(profile, Vec3::Z, d, &p)?;
    let s = Support::Surface(Surface::Offset(Box::new(offset)));
    let uv = segment(Point3::new(0., -1., 0.), Point3::new(1., 1., 0.))?;
    let trace = shared_carrier(&s, &uv, false, &p)?;
    let endpoints = [0., 1.].map(|t| trace.eval(t).point);
    for j in 0..=16 {
        let t = f64::from(j) / 16.;
        let h = (1. + 4. * t * t).sqrt();
        let point = Point3::new(t + 2. * d * t / h, t * t - d / h, 2. * t - 1.);
        let du = Vec3::new(1., 2. * t, 0.) * (1. + 2. * d / h.powi(3));
        let value = trace.eval(t);
        assert!(value.point.distance(point) <= p.solver());
        assert!((value.d1 - du - Vec3::Z * 2.).length() <= p.solver());
    }
    let surfaces = BTreeMap::from([(0, s)]);
    let mut sides = [0, 1].map(|id| Side {
        id,
        surface: 0,
        uv: uv.clone(),
        endpoints,
    });
    carrier(&sides, &surfaces, false, tol, &p)?;
    sides[1].uv = BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![
            uv.points()[0],
            Point3::new(0.5, 8. * tol, 0.),
            uv.points()[1],
        ],
        None,
    )?;
    assert!(carrier(&sides, &surfaces, false, tol, &p).is_err());
    Ok(())
}

#[test]
fn a_shared_pcurve_ring_needs_a_spatially_closed_period() -> Result<()> {
    let p = Precision::DEFAULT;
    let s = Support::Surface(Surface::Cylinder(Cylinder::new(Frame::WORLD, 10., &p)?));
    let open = segment(Point3::ORIGIN, Point3::new(1., 0., 0.))?;
    shared_carrier(&s, &open, false, &p)?;
    assert!(shared_carrier(&s, &open, true, &p).is_err());
    let periodic = |gap| -> Result<BCurve> {
        BCurve::new(
            1,
            vec![0., 0., 1., 2., 3., 3.],
            vec![
                Point3::ORIGIN,
                Point3::new(0.5, 1., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(gap, 0., 0.),
            ],
            None,
        )?
        .into_periodic(&p)
    };
    let closed = shared_carrier(&s, &periodic(0.)?, true, &p)?;
    assert!(closed.range().periodic);
    // The angle gap passes the UV test but the cylinder amplifies it.
    let gap = periodic(p.linear() / 2.)?;
    assert!(shared_carrier(&s, &gap, true, &p).is_err());
    assert!(shared_carrier(&s, &gap, false, &p).is_err());
    Ok(())
}

#[test]
fn a_shared_pcurve_cannot_jump_between_disconnected_supports() -> Result<()> {
    let knots = vec![0., 0., 0.5, 0.5, 1., 1.];
    let profile = [1., 2., 4., 5.].map(|x| Point3::new(x, 0., x));
    let c = Curve::BCurve(BCurve::new(1, knots.clone(), profile.to_vec(), None)?);
    let patch = gensolid_geom::BSurface::new(
        1,
        1,
        knots,
        vec![0., 0., 1., 1.],
        4,
        2,
        profile.into_iter().flat_map(|q| [q, q + Vec3::Y]).collect(),
        None,
    )?;
    for s in [
        Support::Spin(c.clone(), Point3::ORIGIN, Vec3::Z),
        Support::Sweep(c, Vec3::Y),
        Support::Surface(Surface::BSurface(patch)),
    ] {
        assert!(check_shared_support(&s).is_err());
    }
    Ok(())
}

#[test]
fn a_trimmed_spun_pcurve_keeps_both_velocity_components() -> Result<()> {
    use std::f64::consts::FRAC_PI_2;
    let p = Precision::DEFAULT;
    let origin = Point3::new(3., -1., 2.);
    let profile = segment(origin + Vec3::X * 2., origin + Vec3::new(3., 3., 0.))?;
    let s = Support::Spin(Curve::BCurve(profile), origin, Vec3::Y);
    check_shared_support(&s)?;
    let uv = segment(Point3::ORIGIN, Point3::new(1., FRAC_PI_2, 0.))?;
    let Curve::SurfaceTrace(c) = shared_carrier(&s, &uv, false, &p)? else {
        return Err(gensolid_core::Error::internal("missing shared trace"));
    };
    let cut = c.trim([0.25, 0.75])?;
    for t in [0.25, 0.5, 0.75] {
        let (sin, cos) = (FRAC_PI_2 * t).sin_cos();
        let radial = Vec3::new(cos, 0., -sin);
        let tangent = Vec3::new(-sin, 0., -cos);
        let point = origin + radial * (2. + t) + Vec3::Y * (3. * t);
        let velocity = radial + tangent * ((2. + t) * FRAC_PI_2) + Vec3::Y * 3.;
        let value = cut.eval(t);
        assert!(value.point.distance(point) <= p.solver());
        assert!((value.d1 - velocity).length() <= p.solver());
    }
    Ok(())
}

#[test]
fn meridian_and_parallel_of_a_spun_profile_use_distinct_axes() -> Result<()> {
    let p = Precision::DEFAULT;
    let profile = segment(Point3::new(1., 0., 0.), Point3::new(2., 0., 1.))?;
    let surfaces = BTreeMap::from([(
        0,
        Support::Spin(Curve::BCurve(profile), Point3::ORIGIN, Vec3::Z),
    )]);
    for (uv, ends, parallel) in [
        (
            [
                Point3::ORIGIN,
                Point3::new(0., std::f64::consts::FRAC_PI_2, 0.),
            ],
            [Point3::new(1., 0., 0.), Point3::new(0., 1., 0.)],
            true,
        ),
        (
            [
                Point3::new(1., std::f64::consts::FRAC_PI_2, 0.),
                Point3::new(0., std::f64::consts::FRAC_PI_2, 0.),
            ],
            [Point3::new(0., 2., 1.), Point3::new(0., 1., 0.)],
            false,
        ),
    ] {
        let line = segment(uv[0], uv[1])?;
        let sides = [0, 1].map(|id| Side {
            id,
            surface: 0,
            uv: line.clone(),
            endpoints: ends,
        });
        let (curve, r) = carrier(&sides, &surfaces, false, p.linear(), &p)?;
        assert_eq!(matches!(curve, Curve::Circle(_)), parallel);
        for (t, pt) in [r.lo, r.hi].into_iter().zip(ends) {
            assert!(curve.eval(t).point.distance(pt) < p.solver())
        }
    }
    Ok(())
}

#[test]
fn non_isoparametric_lifts_respect_the_crease_of_a_rational_patch() -> Result<()> {
    use gensolid_geom::BSurface;
    let p = Precision::DEFAULT;
    let endpoints = [Point3::ORIGIN, Point3::new(1., 1., 0.)];
    let side = |id| -> Result<Side> {
        Ok(Side {
            id,
            surface: id,
            uv: segment(endpoints[0], endpoints[1])?,
            endpoints,
        })
    };
    let sides = [side(0)?, side(1)?];
    for raise in [false, true] {
        let mut poles = Vec::new();
        for i in 0..=4 {
            for v in [0., 1.] {
                let z = if raise && i == 1 {
                    p.linear() * 32.
                } else {
                    0.
                };
                poles.push(Point3::new(f64::from(i) / 4., v, z));
            }
        }
        let bs = BSurface::new(
            1,
            1,
            vec![0., 0., 0.25, 0.5, 0.75, 1., 1.],
            vec![0., 0., 1., 1.],
            5,
            2,
            poles,
            Some(vec![2.; 10]),
        )?;
        let surfaces = BTreeMap::from([
            (
                0,
                Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
            ),
            (1, Support::Surface(Surface::BSurface(bs))),
        ]);
        let r = carrier(&sides, &surfaces, false, p.linear(), &p);
        // The endpoint and midpoint positions on both supports agree in
        // either case. A crease at the first quarter must still be tested.
        if raise {
            assert!(r.is_err())
        } else {
            r?;
        }
    }
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(16))]
    #[test]
    fn restricting_an_unclamped_spline_keeps_its_basis(
        lo in 0.0f64..1.9,hi in 2.1f64..4.,
        weight in 0.1f64..4., t in 0.0f64..1.,
    ){
        let p=Precision::DEFAULT;
        let c=BCurve::new(2,(-2..=6).map(f64::from).collect(),
            (0..6).map(|i| Point3::new(f64::from(i),f64::from(i%3),0.)).collect(),
            Some(vec![1.,weight,2.,weight,1.,weight]))?;
        let sub=restrict::trim(&c,[lo,hi])?;
        for u in [lo,lo+(hi-lo)*t,hi] {
            prop_assert!(sub.eval(u).point.distance(c.eval(u).point)<p.solver());
            prop_assert!((sub.eval(u).d1-c.eval(u).d1).length()<p.linear());
        }
    }

    #[test]
    fn two_uv_traces_keep_an_exact_helical_edge(
        angle in 0.0f64..std::f64::consts::TAU,
        radius in 0.1f64..2.,
        z in -1.0f64..1.,
        height in 0.1f64..1.,
        t in 0.0f64..1.,
    ){
        let p=Precision::DEFAULT;
        let (s,c)=angle.sin_cos();
        let frame=Frame::new(Point3::new(c,s,z),Vec3::new(c,s,z),Vec3::new(-s,c,0.),&p)?;
        let turned=Frame::new(frame.origin(),frame.z(),-frame.x(),&p)?;
        let surface=Cylinder::new(frame,radius,&p)?;
        let surfaces=BTreeMap::from([
            (0,Support::Surface(Surface::Cylinder(surface))),
            (1,Support::Surface(Surface::Cylinder(Cylinder::new(turned,radius,&p)?))),
        ]);
        let endpoints=[surface.eval(0.,0.).point,surface.eval(1.,height).point];
        let side=|id,offset|->Result<Side>{Ok(Side{id,surface:id,
            uv:segment(Point3::new(offset,0.,0.),Point3::new(offset+1.,height,0.))?,endpoints})};
        let (curve,r)=carrier(&[side(0,0.)?,side(1,std::f64::consts::PI)?],&surfaces,false,p.linear()*4096.,&p)?;
        prop_assert!(matches!(curve,Curve::SurfaceTrace(_)));
        let d=curve.eval(r.lo+(r.hi-r.lo)*t);
        let witness=surface.eval(t,height*t);
        prop_assert!(d.point.distance(witness.point)<p.solver());
        prop_assert!((d.d1-witness.du-witness.dv*height).length()<p.solver());
    }
}

#[test]
fn different_parameter_speeds_preserve_the_original_polyline() -> Result<()> {
    let p = Precision::DEFAULT;
    let surfaces = BTreeMap::from([(
        1,
        Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
    )]);
    let endpoints = [Point3::ORIGIN, Point3::new(1., 0., 0.)];
    let [a, b] = endpoints;
    let other = BCurve::new(
        1,
        vec![0., 0., 0.25, 1., 1.],
        vec![a, Point3::new(0.5, 0., 0.), b],
        None,
    )?;
    let mut sides = [
        Side {
            id: 1,
            surface: 1,
            uv: segment(a, b)?,
            endpoints,
        },
        Side {
            id: 2,
            surface: 1,
            uv: other,
            endpoints,
        },
    ];
    let tol = p.linear() * 16.;
    assert!(carrier(&sides, &surfaces, false, tol, &p).is_err());
    let (curve, r) = lift::align::resolve(&mut sides, &surfaces, false, tol, &p)?;
    for i in 0..=16 {
        let f = f64::from(i) / 16.;
        let q = sides[1].uv.eval(f).point;
        assert!(q.distance(curve.eval(r.lo + (r.hi - r.lo) * f).point) <= tol);
    }
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(20))]
    #[test]
    fn generator_and_plane_preserve_distinct_uv_coordinates(
        x in -2f64..2.,y in -2f64..2.,radius in 0.01f64..1.,height in 0.001f64..3.
    ){
        let p=Precision::DEFAULT;
        let f=Frame::from_axis(Point3::new(x,y,x+y),Vec3::new(x,y,1.),&p).unwrap();
        let o=f.origin()+f.x()*radius;
        let g=Frame::new(o,f.y(),f.z(),&p).unwrap();
        let surfaces=BTreeMap::from([
            (1,Support::Surface(Surface::Cylinder(Cylinder::new(f,radius,&p).unwrap()))),
            (2,Support::Surface(Surface::Plane(Plane::new(g)))),
        ]);
        let endpoints=[o,o+f.z()*height];
        let sides=[
            Side{id:0,surface:1,uv:segment(Point3::ORIGIN,Point3::new(0.,height,0.)).unwrap(),endpoints},
            Side{id:1,surface:2,uv:segment(Point3::ORIGIN,Point3::new(height,0.,0.)).unwrap(),endpoints},
        ];
        let (curve,range)=carrier(&sides,&surfaces,false,p.default_local(),&p).unwrap();
        prop_assert!(matches!(curve,Curve::Line(_)));
        prop_assert!(curve.eval(range.lo).point.distance(o)<=p.default_local());
        prop_assert!(curve.eval(range.hi).point.distance(endpoints[1])<=p.default_local());
    }
}

#[test]
fn coincident_endpoints_do_not_authorize_an_incompatible_interior() -> Result<()> {
    let p = Precision::DEFAULT;
    let surfaces = BTreeMap::from([(
        1,
        Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
    )]);
    let [a, b] = [Point3::ORIGIN, Point3::new(1., 0., 0.)];
    let reference = Side {
        id: 0,
        surface: 1,
        uv: segment(a, b)?,
        endpoints: [a, b],
    };
    let spline = BCurve::new(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        vec![
            a,
            Point3::new(1. / 3., p.linear() * 32., 0.),
            Point3::new(2. / 3., -p.linear() * 32., 0.),
            b,
        ],
        None,
    )?;
    let other = Side {
        id: 1,
        surface: 1,
        uv: spline,
        endpoints: [a, b],
    };
    // Even the midpoints coincide. Interior spans still have to agree.
    assert!(
        reference
            .uv
            .eval(0.5)
            .point
            .distance(other.uv.eval(0.5).point)
            < p.linear()
    );
    assert!(carrier(&[reference, other], &surfaces, false, p.linear(), &p).is_err());
    Ok(())
}

#[test]
fn mismatched_trim_limits_and_internal_breaks_are_rejected() -> Result<()> {
    let p = Precision::DEFAULT;
    let surfaces = BTreeMap::from([(
        1,
        Support::Surface(Surface::Plane(Plane::new(Frame::WORLD))),
    )]);
    let [a, b] = [Point3::ORIGIN, Point3::new(1., 0., 0.)];
    let side = |id, uv| Side {
        id,
        surface: 1,
        uv,
        endpoints: [a, b],
    };
    let mut wrong = side(1, segment(a, b)?);
    wrong.endpoints.reverse();
    assert!(
        carrier(
            &[wrong, side(2, segment(a, b)?)],
            &surfaces,
            false,
            p.linear(),
            &p
        )
        .is_err()
    );
    let broken = BCurve::new(
        1,
        vec![0., 0., 0.5, 0.5, 1., 1.],
        vec![a, Point3::new(0.25, 0., 0.), Point3::new(0.5, 0., 0.), b],
        None,
    )?;
    assert!(
        carrier(
            &[side(1, broken), side(2, segment(a, b)?)],
            &surfaces,
            false,
            p.linear(),
            &p
        )
        .is_err()
    );
    Ok(())
}

#[test]
fn translated_spline_section_reverses_its_trim_without_fitting() -> Result<()> {
    let p = Precision::DEFAULT;
    let profile = BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![
            Point3::ORIGIN,
            Point3::new(0.5, 1., 0.),
            Point3::new(1., 0., 0.),
        ],
        None,
    )?;
    let plane = Frame::new(Point3::new(0., 0., 1.), Vec3::Z, Vec3::X, &p)?;
    let surfaces = BTreeMap::from([
        (1, Support::Sweep(Curve::BCurve(profile.clone()), Vec3::Z)),
        (2, Support::Surface(Surface::Plane(Plane::new(plane)))),
    ]);
    let endpoints = [0.75, 0.25].map(|t| profile.eval(t).point + Vec3::Z);
    let sides = [
        Side {
            id: 1,
            surface: 1,
            uv: segment(Point3::new(0.75, 1., 0.), Point3::new(0.25, 1., 0.))?,
            endpoints,
        },
        Side {
            id: 2,
            surface: 2,
            uv: profile.trim([0.25, 0.75])?.reversed()?,
            endpoints,
        },
    ];
    let (curve, range) = carrier(&sides, &surfaces, false, p.linear() * 1024., &p)?;
    assert!(matches!(curve, Curve::BCurve(_)));
    for t in [0., 0.25, 0.5, 0.75, 1.] {
        let q = curve.eval(range.lo + (range.hi - range.lo) * t).point;
        assert!(q.distance(profile.eval(0.75 - 0.5 * t).point + Vec3::Z) <= p.default_local());
    }
    Ok(())
}

#[test]
fn circular_ring_requires_one_turn_on_both_sides() -> Result<()> {
    use std::f64::consts::TAU;
    let p = Precision::DEFAULT;
    let surfaces = BTreeMap::from([(
        1,
        Support::Surface(Surface::Cylinder(Cylinder::new(Frame::WORLD, 1., &p)?)),
    )]);
    let side = |id, t| -> Result<Side> {
        Ok(Side {
            id,
            surface: 1,
            uv: segment(Point3::ORIGIN, Point3::new(t, 0., 0.))?,
            endpoints: [Point3::new(1., 0., 0.); 2],
        })
    };
    let turns = [side(1, TAU.next_up())?, side(2, TAU)?];
    let (_, r) = carrier(&turns, &surfaces, true, p.default_local(), &p)?;
    assert!(r.periodic);
    let mismatch = [side(1, TAU)?, side(2, 2. * TAU)?];
    assert!(carrier(&mismatch, &surfaces, true, p.default_local(), &p).is_err());
    Ok(())
}

#[test]
fn homogeneous_uv_poles_preserve_weights_and_negative_cone_coordinates() -> Result<()> {
    let p = Precision::DEFAULT;
    let mut geom = xt::CurveGeometry {
        id: 0,
        sense: xt::Sense::Positive,
        owner: None,
        source: xt::SourceNodeRef {
            node_index: 1,
            node_type: 134,
            type_name: String::from("BCURVE"),
            node_id: None,
            byte_range: 0..1,
        },
        kind: K::Nurbs(xt::NurbsCurve {
            degree: 1,
            control_vertex_count: 2,
            vertex_dimension: 3,
            knot_type: 5,
            periodic: false,
            closed: false,
            rational: true,
            curve_form: 1,
            control_vertices: vec![vec![1., 2., 1.], vec![6., 8., 2.]],
            knots: vec![0., 1.],
            knot_multiplicities: vec![2, 2],
            sources: vec![],
        }),
    };
    let uv = parameter_curve(&geom, true, &p)?;
    assert_eq!(
        uv.points(),
        &[Point3::new(-1., -2., 0.), Point3::new(-3., -4., 0.)]
    );
    assert_eq!(uv.weights(), Some(&[1., 2.][..]));
    if let K::Nurbs(n) = &mut geom.kind {
        n.periodic = true;
    }
    assert!(parameter_curve(&geom, false, &p).is_err());
    Ok(())
}
