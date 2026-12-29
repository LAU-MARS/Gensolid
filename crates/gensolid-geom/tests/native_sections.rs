//! Support equations, orientation and singular limits of imported sections.
use gensolid_core::{Precision, Result};
use gensolid_geom::{
    BSurface, Cylinder, CylinderSection, PatchSection, Plane, Sphere, Surface, Torus, TorusSection,
};
use gensolid_math::{Frame, Point3, Vec3};
use proptest::prelude::*;
use std::f64::consts::TAU;

const P: Precision = Precision::DEFAULT;

fn curved_sheet(f: Frame, scale: f64, middle: f64) -> Result<BSurface> {
    let mut net = Vec::new();
    for (x, z) in [(0., 0.25), (0.5, middle), (1., 0.75)] {
        for y in [0., 1.] {
            net.push(f.to_world(Vec3::new(x, y, y - z) * scale));
        }
    }
    BSurface::new(
        2,
        1,
        vec![0., 0., 0., 1., 1., 1.],
        vec![0., 0., 1., 1.],
        3,
        2,
        net,
        None,
    )
}

#[test]
fn endpoint_agreement_alone_is_not_a_spline_section() -> Result<()> {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    // The zero leaves the patch between the two valid endpoints.
    let patch = curved_sheet(Frame::WORLD, 1., 3.)?;
    let ends = [[0., 0.25], [1., 0.75]];
    assert!(PatchSection::new(&patch, &plane, &ends, &P).is_err());
    let patch = curved_sheet(Frame::WORLD, 1., 0.25)?;
    let backtrack = [ends[0], [0.75, 0.53125], [0.5, 0.375], ends[1]];
    assert!(PatchSection::new(&patch, &plane, &backtrack, &P).is_err());
    Ok(())
}

#[test]
fn section_rejects_amplified_seam_error_and_rank_loss() -> Result<()> {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let gap = P.linear() * 0.5;
    let mut net = Vec::new();
    for (u, x) in [(0., 0.), (0.25, 0.25), (0.75, -0.25), (1., 0.)] {
        for v in [0., 1.] {
            net.push(Point3::new(x, v, gap * (20. * (v - 0.5) + u)));
        }
    }
    let patch = BSurface::new(
        1,
        1,
        vec![0., 0., 0.25, 0.75, 1., 1.],
        vec![0., 0., 1., 1.],
        4,
        2,
        net,
        None,
    )?
    .with_periods(true, false, &P)?;
    // The faces match at the seam within linear precision but the two
    // one-sided roots are at v=.45 and v=.5.
    assert!(PatchSection::new(&patch, &plane, &[[0.9, 0.455], [0.1, 0.495]], &P).is_err());

    let mut folded = Vec::new();
    for x in [0., 1.2, -0.2, 1.] {
        for v in [0., 1.] {
            folded.push(Point3::new(x, v, v - 0.5));
        }
    }
    let folded = BSurface::new(
        3,
        1,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        vec![0., 0., 1., 1.],
        4,
        2,
        folded,
        None,
    )?;
    assert!(PatchSection::new(&folded, &plane, &[[0., 0.5], [1., 0.5]], &P).is_err());
    Ok(())
}

#[test]
fn rational_section_resolves_roots_far_from_the_midpoint() -> Result<()> {
    // The endpoint roots are both at v=1/2. At u=1/2 the middle
    // weight puts the root more than 100 binary subdivisions from it.
    let mut net = Vec::new();
    for x in [0., 0.5, 1.] {
        for z in [-1., 1.] {
            net.push(Point3::new(x, z, z));
        }
    }
    let patch = BSurface::new(
        2,
        1,
        vec![0., 0., 0., 1., 1., 1.],
        vec![0., 0., 1., 1.],
        3,
        2,
        net,
        Some(vec![1., 1., 1., 2_f64.powi(160), 1., 1.]),
    )?;
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let branch = PatchSection::new(&patch, &plane, &[[0., 0.5], [1., 0.5]], &P)?;
    let q = branch.eval(0.5);
    assert!(q.point.z.abs() <= P.solver());
    assert!(q.d1.is_finite());
    Ok(())
}

#[test]
fn sphere_section_is_solved_between_witnesses() -> Result<()> {
    let plane = BSurface::new(
        1,
        1,
        vec![0., 0., 1., 1.],
        vec![0., 0., 1., 1.],
        2,
        2,
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(0., 2., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(1., 2., 0.),
        ],
        None,
    )?;
    let sphere = Surface::Sphere(Sphere::new(Frame::WORLD, 1., &P)?);
    let branch = PatchSection::new(&plane, &sphere, &[[0., 0.5], [0.6, 0.4]], &P)?;
    for i in 0..=64 {
        let q = branch.eval(f64::from(i) * 0.6 / 64.);
        assert!((q.point.to_vec().length() - 1.).abs() < P.solver());
        assert!(q.point.to_vec().dot(q.d1).abs() < P.solver());
    }
    Ok(())
}

proptest! {
    #[test]
    fn curved_section_keeps_implicit_derivative_in_random_frames(
        theta in 0.0..TAU,phi in 0.0..TAU,xyz in prop::array::uniform3(-1.0..1.0),
        scale in 0.01f64..3.,t in 0.0f64..1.,reverse in any::<bool>()
    ){
        let (s,c)=theta.sin_cos();
        let (a,b)=phi.sin_cos();
        let [x,y,z]=xyz;
        let frame=Frame::new(Point3::new(x,y,z),Vec3::new(a*c,a*s,b),Vec3::new(-s,c,0.),&P)?;
        let patch=curved_sheet(frame,scale,0.25)?;
        let mut witnesses=[[0.,0.25],[0.5,0.375],[1.,0.75]];
        if reverse{witnesses.reverse()}
        let section=PatchSection::new(&patch,&Surface::Plane(Plane::new(frame)),&witnesses,&P)?;
        let q=section.eval(t);
        let x=if reverse{1.-t}else{t};
        let expected=frame.to_world(Vec3::new(x,0.25+0.5*x*x,0.)*scale);
        prop_assert!(expected.distance(q.point)<P.solver());
        let tangent=(frame.x()+frame.y()*x)*if reverse{-scale}else{scale};
        prop_assert!((tangent-q.d1).length()<P.solver());
    }

    #[test]
    fn terminated_sections_have_finite_one_sided_tangents(
        radius in 0.01f64..3.,t in 0.0f64..TAU,side in prop::sample::select(vec![1.,-1.])
    ){
        let axis=Frame::from_axis(Point3::new(radius,0.,0.),Vec3::Y,&P)?;
        let a=Cylinder::new(axis,radius,&P)?;
        let b=Cylinder::new(Frame::WORLD,2.*radius,&P)?;
        let endpoint=Point3::new(2.*radius,0.,0.);
        let seed=Point3::new(0.,side*2.*radius,0.);
        let sec=CylinderSection::terminated(a,b,seed,[endpoint;2],false,&P)?;
        let torus=Torus::new(Frame::WORLD,3.*radius,radius,&P)?;
        let plane=Plane::new(Frame::from_axis(endpoint,Vec3::X,&P)?);
        let seed=Point3::new(2.*radius,side*12f64.sqrt()*radius,0.);
        let arc=TorusSection::terminated(plane,torus,seed,[endpoint;2],false,&P)?;
        prop_assert!(!sec.range().periodic && !arc.range().periodic);
        for t in [0.,t,TAU]{
            let q=sec.eval(t);
            let v=q.point;
            prop_assert!(q.d1.is_finite() && q.d1.length()>P.linear());
            prop_assert!(((v.x-radius).hypot(v.z)-radius).abs()<P.solver());
            prop_assert!((v.x.hypot(v.y)-2.*radius).abs()<P.solver());
            let q=arc.eval(t);
            let v=q.point;
            prop_assert!(q.d1.is_finite() && q.d1.length()>P.linear());
            prop_assert!((v.x-2.*radius).abs()<P.solver());
            prop_assert!(((v.x.hypot(v.y)-3.*radius).hypot(v.z)-radius).abs()<P.solver());
        }
        let off=Plane::new(Frame::from_axis(endpoint+Vec3::X*(P.linear()*0.5),Vec3::X,&P)?);
        prop_assert!(TorusSection::terminated(off,torus,seed,[endpoint;2],false,&P).is_err());
    }
}
