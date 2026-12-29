//! Regression coverage for trimmed splines with adjacent floating-point knots.
use gensolid_core::{Precision, Result};
use gensolid_geom::{BCurve, BSurface, Curve, GeomStore, ProjectionKind, Surface};
use gensolid_math::Point3;

const P: Precision = Precision::DEFAULT;

fn knots() -> Vec<f64> {
    vec![0., 0., 0.5, 0.5_f64.next_up(), 1., 1.]
}

#[test]
fn a_single_float_span_does_not_mask_a_better_interior_solution() -> Result<()> {
    let mut g = GeomStore::new();
    let poles = [P.solver() * 0.5, 1., -1., 1.].map(|x| Point3::new(x, 0., 0.));
    let c = g.add_curve(Curve::BCurve(BCurve::new(
        1,
        knots(),
        poles.to_vec(),
        None,
    )?))?;
    // The lower endpoint lies within solver precision, but the final span
    // has a better projection. It must still be searched.
    let q = g.project_to_curve(c, Point3::ORIGIN, &P)?;
    assert_eq!(q.kind, ProjectionKind::NumericalCandidate);
    assert!(q.param > 0.5 && q.distance < P.solver() * 0.5);
    // An unresolved interval must still prevent a claim of convergence
    // when the best known answer lies farther than solver precision.
    assert!(g.project_to_curve(c, Point3::new(0., 1., 0.), &P).is_err());
    Ok(())
}

#[test]
fn patch_projection_excludes_only_provably_distant_knot_cells() -> Result<()> {
    let mut g = GeomStore::new();
    let poles = [0., 1., 2., 3.]
        .into_iter()
        .flat_map(|x| [0., 1.].map(|y| Point3::new(x, y, 0.)))
        .collect();
    let s = g.add_surface(Surface::BSurface(BSurface::new(
        1,
        1,
        knots(),
        vec![0., 0., 1., 1.],
        4,
        2,
        poles,
        Some(vec![1., 2., 1., 2., 1., 2., 1., 2.]),
    )?))?;
    for x in [0.25, 2.75] {
        let q = g.project_to_surface(s, Point3::new(x, 0.5, 0.25), &P)?;
        assert_eq!(q.kind, ProjectionKind::NumericalCandidate);
        assert!(q.point.distance(Point3::new(x, 0.5, 0.)) <= P.solver());
    }
    // The middle cell has no representable interior and its active poles
    // straddle this query. No other cell can resolve the minimum.
    assert!(
        g.project_to_surface(s, Point3::new(1.5, 0.5, 0.25), &P)
            .is_err()
    );
    Ok(())
}
