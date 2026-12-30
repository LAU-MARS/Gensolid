//! A finite spline support can end just inside a transmitted trim. Use
//! the original end polynomial only for excursions inside the edge tube.
//! All lifts and the owning face must see the same continued surface.
use super::*;
use gensolid_geom::{BSurface, Surface};

fn unsupported() -> Error {
    Error::unimplemented("XT fin leaves the spline support domain")
}

fn extend(patch: &BSurface, inputs: &[(BCurve, f64)], p: &Precision) -> Result<Option<BSurface>> {
    let (u, v) = patch.ranges();
    let mut bounds = [[u.lo, u.hi], [v.lo, v.hi]];
    let mut limits = Vec::new();
    for (c, tol) in inputs {
        let mut uv = c.clone();
        lift::tighten_hull(&mut uv, u, v, p)?;
        let mut shift = [0f64; 2];
        for q in uv.points() {
            for (axis, (x, r)) in [(q.x, u), (q.y, v)].into_iter().enumerate() {
                if r.periodic || (x >= r.lo && x <= r.hi) {
                    continue;
                }
                let d = Interval::point(x) - Interval::point(r.normalize(x));
                shift[axis] = shift[axis].max(d.hi().abs().max(d.lo().abs()));
                bounds[axis][0] = bounds[axis][0].min(x);
                bounds[axis][1] = bounds[axis][1].max(x);
            }
        }
        if shift.iter().any(|&d| d > 0.) {
            limits.push((shift, *tol));
        }
    }
    if limits.is_empty() {
        return Ok(None);
    }
    let mut s = patch.clone();
    for (axis, r) in [u, v].into_iter().enumerate() {
        for (x, end) in bounds[axis].into_iter().zip([r.lo, r.hi]) {
            if !restrict::same(x, end) {
                s = s.continued(axis == 0, x, p)?;
            }
        }
    }
    let (a, b) = s.counts();
    let (du, dv) = s.degrees();
    let (ku, kv) = s.knots();
    let [su, sv, ..] = derivatives(s.points(), s.weights(), [a, b], [du, dv], [ku, kv])?;
    // Positive weights bound the actual parameter excursion by the
    // control hull. Bound spatial travel back to the original patch
    // using partial derivatives on the *enlarged* rectangle.
    for ([x, y], tol) in limits {
        let i = Interval::point;
        let distance = i(su) * i(x) + i(sv) * i(y);
        if (i(tol) - distance).sign() != Some(Sign::Positive) {
            return Err(unsupported());
        }
    }
    Ok(Some(s))
}

pub(super) fn supports(
    index: &Index<'_>,
    model: &BrepModel,
    shared: &BTreeMap<BrepId, bool>,
    p: &Precision,
) -> Result<BTreeMap<BrepId, BSurface>> {
    let mut trims = BTreeMap::<BrepId, Vec<(BCurve, f64)>>::new();
    let mut scratch = Prepared::default();
    for edge in &model.edges {
        if edge.curve.is_some() {
            continue;
        }
        let Some(tol) = edge.tolerance else {
            continue;
        };
        for &fin in &edge.half_edges {
            let side = index.side(fin, edge.id, &mut scratch, p)?;
            if matches!(
                lookup(&index.surfaces, side.surface)?.kind,
                xt::SurfaceKind::Nurbs(_)
            ) {
                trims.entry(side.surface).or_default().push((side.uv, tol));
            }
        }
    }
    for g in &model.curves {
        if shared.contains_key(&g.id)
            && let K::SurfaceParametric {
                surface,
                parameter_curve: uv,
                ..
            } = g.kind
            && matches!(
                lookup(&index.surfaces, surface)?.kind,
                xt::SurfaceKind::Nurbs(_)
            )
        {
            let c = parameter_curve(lookup(&index.curves, uv)?, false, p)?;
            trims.entry(surface).or_default().push((c, p.solver()));
        }
    }
    let mut patches = BTreeMap::new();
    for (id, inputs) in trims {
        let Surface::BSurface(patch) = crate::import::surface(lookup(&index.surfaces, id)?, p)?
        else {
            return Err(unsupported());
        };
        if let Some(s) = extend(&patch, &inputs, p)? {
            patches.insert(id, s);
        }
    }
    Ok(patches)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn extension_has_a_spatial_bound_on_the_changed_support() -> Result<()> {
        let p = Precision::DEFAULT;
        let k = vec![0., 0., 1., 1.];
        let s = BSurface::new(
            1,
            1,
            k.clone(),
            k.clone(),
            2,
            2,
            vec![
                Point3::ORIGIN,
                Point3::new(0., 4., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(1., 4., 0.),
            ],
            None,
        )?;
        let x = p.linear();
        let curve = BCurve::new(
            1,
            k,
            vec![Point3::new(0., -x, 0.), Point3::new(1., -x, 0.)],
            None,
        )?;
        let extended = extend(&s, &[(curve.clone(), x * 5.)], &p)?.ok_or_else(unsupported)?;
        assert!(
            extended
                .eval(0.5, -x)
                .point
                .distance(Point3::new(0.5, -4. * x, 0.))
                < p.solver()
        );
        assert!(extend(&s, &[(curve, x * 3.)], &p).is_err());
        Ok(())
    }
}
