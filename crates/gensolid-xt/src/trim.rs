//! Ordinary 3D edge trims. The edge owns the two limits in Gensolid.
//! Confirm both transmitted points before using the analytic carrier.
//! Spatial intersections are reparameterized by the exact kernel curve.

use gensolid_core::{Error, Precision, Result, effective_tolerance};
use gensolid_geom::{Curve, CurveId, GeomStore};
use gensolid_math::{Interval, Point3, Sign};
use gensolid_topo::{Edge, Model, Sense};
use parasolid_core::brep::{CurveGeometry, CurveKind};

pub(crate) struct Limits {
    ends: [Point3; 2],
    full_period: bool,
}

/// The resulting BCurve alone does not retain intersection provenance.
/// Keep the stronger ambiguity check local to directed section trims.
pub(crate) enum Trim {
    Ordinary(Limits),
    Section(Limits),
}

impl Trim {
    pub(crate) fn check(&self, model: &Model, edge: &Edge, p: &Precision) -> Result<()> {
        match self {
            Self::Ordinary(limits) => limits.check(model, edge, p),
            Self::Section(limits) => limits.check_vertices(model, edge, p, true),
        }
    }
}

impl Limits {
    /// Projection onto the whole basis cannot tell two complementary arcs
    /// apart. Compare endpoints in increasing kernel parameter order.
    pub(crate) fn check(&self, model: &Model, edge: &Edge, p: &Precision) -> Result<()> {
        self.check_vertices(model, edge, p, false)
    }

    fn check_vertices(
        &self,
        model: &Model,
        edge: &Edge,
        p: &Precision,
        from_section: bool,
    ) -> Result<()> {
        match (edge.start, edge.end) {
            (Some(a), Some(b)) => {
                let section = edge
                    .curve
                    .map(|id| model.geom().curve(id))
                    .transpose()?
                    .is_some_and(is_section)
                    || from_section;
                for (k, id) in [a, b].into_iter().enumerate() {
                    let v = model.vertex(id)?;
                    let radius = effective_tolerance(v.tolerance, p)
                        + effective_tolerance(edge.tolerance, p);
                    if !v.point.is_finite() || v.point.distance(self.ends[k]) > radius {
                        return Err(Error::unimplemented(
                            "XT trim does not match the directed edge limits",
                        ));
                    }
                    if section && v.point.distance(self.ends[1 - k]) <= radius {
                        return Err(ambiguous());
                    }
                }
            }
            (None, None) if self.full_period => {}
            _ => return Err(Error::unimplemented("incomplete XT trimmed ring edge")),
        }
        Ok(())
    }
}

pub(crate) fn carrier(
    geometry: &CurveGeometry,
    store: &GeomStore,
    base_id: CurveId,
    basis_sense: Sense,
    section: Option<&CurveKind>,
    p: &Precision,
) -> Result<(Curve, Trim)> {
    let basis = store.curve(base_id)?;
    let CurveKind::Trimmed {
        start_parameter: a,
        end_parameter: b,
        start_point,
        end_point,
        ..
    } = geometry.kind
    else {
        return Err(Error::parse("expected a trimmed XT curve"));
    };
    let first = Point3::new(start_point.x, start_point.y, start_point.z);
    let last = Point3::new(end_point.x, end_point.y, end_point.z);
    if !(a.is_finite() && b.is_finite() && first.is_finite() && last.is_finite()) {
        return Err(Error::parse("non-finite XT curve limits"));
    }
    let lo = a.min(b);
    let hi = a.max(b);
    let range = basis.range();
    let span = Interval::point(hi) - Interval::point(lo);
    if span.sign() != Some(Sign::Positive) {
        return Err(Error::parse("indistinct XT trim parameters"));
    }
    let ends = if basis_sense == Sense::Positive {
        [first, last]
    } else {
        [last, first]
    };
    if let Some(CurveKind::Intersection {
        start_points,
        end_points,
        ..
    }) = section
        && (is_section(basis) || finite_conic(basis))
    {
        let direction = if basis_sense == Sense::Positive {
            Sign::Positive
        } else {
            Sign::Negative
        };
        if (Interval::point(b) - Interval::point(a)).sign() != Some(direction) {
            return Err(ambiguous());
        }
        let [a, b] = [start_points, end_points]
            .map(|points| points.first().map(|q| Point3::new(q.x, q.y, q.z)));
        let chart = [a.ok_or_else(ambiguous)?, b.ok_or_else(ambiguous)?];
        check_section(store, base_id, chart, ends, p)?;
        // Finite intersections of quadrics have a rational Bezier
        // parameter, independent of the scalar interval in the XT chart.
        // Restrict the certified branch only after checking its direction.
        let carrier = if let Curve::BCurve(c) = basis {
            let [a, b] = ends.map(|q| store.project_to_curve(base_id, q, p));
            let restricted = Curve::BCurve(c.trim([a?.param, b?.param])?);
            let r = restricted.range();
            for (t, q) in [(r.lo, ends[0]), (r.hi, ends[1])] {
                let point = restricted.eval(t).point;
                if !point.is_finite() || point.distance(q) > p.linear() {
                    return Err(ambiguous());
                }
            }
            restricted
        } else {
            basis.clone()
        };
        return Ok((
            carrier,
            Trim::Section(Limits {
                ends,
                full_period: false,
            }),
        ));
    }
    let turn = Interval::point(std::f64::consts::TAU);
    let angular = Interval::point(p.angular());
    let carrier = match basis {
        Curve::Line(_) => basis.clone(),
        Curve::Circle(_) | Curve::Ellipse(_)
            if (span - turn - angular).sign() == Some(Sign::Negative) =>
        {
            basis.clone()
        }
        Curve::BCurve(c) if lo >= range.lo && hi <= range.hi => Curve::BCurve(c.trim([lo, hi])?),
        // A finite XT trim may request the continuation of an end span.
        // Require a real overlap and both spatial witnesses below. Never
        // extrapolate an unrelated interval or a periodic chart.
        Curve::BCurve(c)
            if !range.periodic
                && (Interval::point(hi.min(range.hi)) - Interval::point(lo.max(range.lo)))
                    .sign()
                    == Some(Sign::Positive) =>
        {
            let mut span = c.clone();
            if lo < range.lo {
                span = span.continued(lo)?;
            }
            if hi > range.hi {
                span = span.continued(hi)?;
            }
            Curve::BCurve(span.trim([lo, hi])?)
        }
        Curve::SurfaceTrace(c) if lo >= range.lo && hi <= range.hi => {
            Curve::SurfaceTrace(Box::new(c.trim([lo, hi])?))
        }
        _ => {
            return Err(Error::unimplemented(
                "XT trim has no supported single carrier interval",
            ));
        }
    };
    for (t, point) in [(a, first), (b, last)] {
        let actual = carrier.eval(t).point;
        if !actual.is_finite() || point.distance(actual) > p.linear() {
            return Err(Error::unimplemented(
                "XT trim endpoints disagree with the basis parameterization",
            ));
        }
    }
    let full_period = carrier.range().periodic
        && (span - turn + angular).sign() == Some(Sign::Positive)
        && first.distance(last) <= p.linear();
    Ok((carrier, Trim::Ordinary(Limits { ends, full_period })))
}

fn finite_conic(c: &Curve) -> bool {
    matches!(c, Curve::BCurve(b)
        if b.degree() == 2 && b.points().len() == 3 && b.weights().is_some() && !c.range().periodic)
}

fn is_section(c: &Curve) -> bool {
    matches!(
        c,
        Curve::CylinderSection(_)
            | Curve::TorusSection(_)
            | Curve::QuadricSection(_)
            | Curve::BlendSection(_)
            | Curve::BlendContact(_)
            | Curve::OffsetSection(_)
            | Curve::PatchSection(_)
    )
}

fn ambiguous() -> Error {
    Error::unimplemented("XT trim is not a directed subarc of its intersection chart")
}

/// XT's scalar parameters are in its own intersection chart, not the
/// natural angle or knot domain of the recovered section. The intersection
/// importer already proved that the chart traverses this oriented branch
/// once in increasing order. Recover its subinterval from the two spatial
/// limits. As for conics, the oriented vertices own the actual trim.
fn check_section(
    store: &GeomStore,
    id: CurveId,
    chart: [Point3; 2],
    ends: [Point3; 2],
    p: &Precision,
) -> Result<()> {
    let curve = store.curve(id)?;
    let parameter = |point: Point3| -> Result<f64> {
        if !point.is_finite() {
            return Err(ambiguous());
        }
        let t = match curve {
            Curve::CylinderSection(c) => c.parameter(point),
            Curve::TorusSection(c) => c.parameter(point),
            Curve::QuadricSection(c) => c.parameter(point),
            // The contact orientation was selected with all XT witnesses.
            // Its native parameter is that of the supporting spine.
            Curve::BlendContact(c) => c.parameter(point),
            Curve::BCurve(_) if finite_conic(curve) => store.project_to_curve(id, point, p)?.param,
            Curve::PatchSection(_) | Curve::BlendSection(_) | Curve::OffsetSection(_) => {
                store.project_to_curve(id, point, p)?.param
            }
            _ => return Err(ambiguous()),
        };
        if !t.is_finite() {
            return Err(ambiguous());
        }
        let witness = store.eval_curve(id, t)?.point;
        if !witness.is_finite() || witness.distance(point) > p.linear() {
            return Err(ambiguous());
        }
        Ok(t)
    };
    if ends[0].distance(ends[1]) <= p.linear() {
        // A coincident trim can mean either a full turn or a zero span.
        return Err(ambiguous());
    }
    // The offset solver certifies the sole directed edge itself, including
    // the transmitted trim limits. Its finite graph has no periodic
    // continuation, even when the parent intersection chart is closed.
    if let Curve::PatchSection(s) = curve
        && s.is_offset()
    {
        let r = s.range();
        for (t, q) in [(r.lo, ends[0]), (r.hi, ends[1])] {
            let point = store.eval_curve(id, t)?.point;
            if !point.is_finite() || point.distance(q) > p.linear() {
                return Err(ambiguous());
            }
        }
        return Ok(());
    }
    let start = parameter(chart[0])?;
    let period = curve.range().period();
    let offset = |q| -> Result<f64> {
        let d = parameter(q)? - start;
        Ok(period.map_or(d, |turn| d.rem_euclid(turn)))
    };
    let delta = chart[0] - chart[1];
    if [delta.x, delta.y, delta.z]
        .into_iter()
        .all(|v| Interval::point(v).sign() == Some(Sign::Zero))
    {
        // A complete, oriented periodic chart has no forbidden cut. Its
        // positive subarc may go through the first witness, including a
        // long arc. Keep the directed start; sorting picks the complement.
        let turn = period.ok_or_else(ambiguous)?;
        let travel = (parameter(ends[1])? - parameter(ends[0])?).rem_euclid(turn);
        if Interval::point(travel).sign() != Some(Sign::Positive)
            || (Interval::point(turn) - Interval::point(travel)).sign() != Some(Sign::Positive)
        {
            return Err(ambiguous());
        }
        return Ok(());
    }
    let length = offset(chart[1])?;
    let mut lo = offset(ends[0])?;
    let mut hi = offset(ends[1])?;
    // Independently rounded XT limits may straddle the periodic cut.
    // Match only the corresponding endpoint, never its complement.
    if ends[0].distance(chart[0]) <= p.linear() {
        lo = 0.;
    }
    if ends[1].distance(chart[1]) <= p.linear() {
        hi = length;
    }
    let i = Interval::point;
    if (i(hi) - i(lo)).sign() != Some(Sign::Positive)
        || !matches!(i(lo).sign(), Some(Sign::Positive | Sign::Zero))
        || !matches!(i(length - hi).sign(), Some(Sign::Positive | Sign::Zero))
    {
        return Err(ambiguous());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_topo::Vertex;

    #[test]
    fn a_reversed_contact_trim_is_limited_by_the_directed_chart() -> Result<()> {
        use gensolid_geom::{Cylinder, CylinderSection, RollingBall};
        use gensolid_math::{Frame, Vec3};
        let p = Precision::DEFAULT;
        let other = Frame::from_axis(Point3::ORIGIN, Vec3::Y, &p)?;
        let path = CylinderSection::new(
            Cylinder::new(Frame::WORLD, 3., &p)?,
            Cylinder::new(other, 5., &p)?,
            Point3::new(3., 0., 4.),
            false,
            &p,
        )?;
        let ball = RollingBall::on_cylinders(
            &path,
            [
                Cylinder::new(Frame::WORLD, 2., &p)?,
                Cylinder::new(other, 6., &p)?,
            ],
            [1., -1.],
            &p,
        )?;
        let mut store = GeomStore::new();
        let contact = ball.contact(true)?.reversed();
        let id = store.add_curve(Curve::BlendContact(Box::new(contact)))?;
        let pt = |u| ball.eval(u, 1.).point;
        let chart = [pt(2.), pt(0.1)];
        check_section(&store, id, chart, [pt(1.7), pt(0.3)], &p)?;
        for ends in [
            [pt(0.3), pt(1.7)],
            [pt(2.1), pt(0.3)],
            [pt(1.7), pt(0.3) + Vec3::Z],
        ] {
            assert!(check_section(&store, id, chart, ends, &p).is_err());
        }
        Ok(())
    }

    #[test]
    fn a_closed_chart_admits_the_positive_long_arc_but_not_a_zero_span() -> Result<()> {
        use gensolid_geom::{Cylinder, QuadricSection, Sphere, Surface};
        use gensolid_math::Frame;
        let p = Precision::DEFAULT;
        let c = Cylinder::new(Frame::WORLD, 1., &p)?;
        // Avoid the coaxial case, which is an ordinary circle.
        let f = Frame::from_axis(Point3::new(0.25, 0., 0.), gensolid_math::Vec3::Z, &p)?;
        let s = Surface::Sphere(Sphere::new(f, 2., &p)?);
        let q = Point3::new(1., 0., (4_f64 - 0.75 * 0.75).sqrt());
        let section = QuadricSection::new(c, &s, q, false, &p)?;
        let mut store = GeomStore::new();
        let id = store.add_curve(Curve::QuadricSection(Box::new(section)))?;
        let pt = |t| store.eval_curve(id, t).map(|q| q.point);
        let ends = [pt(1.75)?, pt(1.5)?];
        check_section(&store, id, [pt(0.)?; 2], ends, &p)?;
        assert!(check_section(&store, id, [pt(0.)?, pt(2.)?], ends, &p).is_err());
        assert!(check_section(&store, id, [pt(0.)?; 2], [ends[0]; 2], &p).is_err());
        Ok(())
    }

    #[test]
    fn a_periodic_section_subarc_may_cross_the_kernel_seam_but_not_its_chart_limits() -> Result<()>
    {
        use gensolid_geom::{Cylinder, QuadricSection, Sphere, Surface};
        use gensolid_math::{Frame, Vec3};
        let p = Precision::DEFAULT;
        let cylinder = Cylinder::new(Frame::WORLD, 1., &p)?;
        let frame = Frame::from_axis(Point3::new(0.25, 0., 0.), Vec3::Z, &p)?;
        let sphere = Surface::Sphere(Sphere::new(frame, 2., &p)?);
        let seed = Point3::new(1., 0., (4_f64 - 0.75 * 0.75).sqrt());
        let branch = QuadricSection::new(cylinder, &sphere, seed, false, &p)?;
        let mut store = GeomStore::new();
        let id = store.add_curve(Curve::QuadricSection(Box::new(branch)))?;
        let curve = store.curve(id)?;
        let pt = |t| curve.eval(t).point;
        let chart = [pt(5.), pt(1.)];
        let ends = [pt(6.), pt(0.5)];
        check_section(&store, id, chart, ends, &p)?;
        check_section(&store, id, chart, chart, &p)?;
        assert!(check_section(&store, id, chart, [ends[1], ends[0]], &p).is_err());
        assert!(check_section(&store, id, chart, [pt(4.), pt(4.5)], &p).is_err());
        assert!(check_section(&store, id, chart, [pt(6.); 2], &p).is_err());
        assert!(check_section(&store, id, chart, [pt(6.), pt(0.5) + Vec3::Z], &p).is_err());
        Ok(())
    }

    #[test]
    fn patch_trim_stays_on_the_recovered_finite_graph() -> Result<()> {
        use gensolid_geom::{BSurface, PatchSection, Plane, Surface};
        use gensolid_math::Frame;
        let p = Precision::DEFAULT;
        let knots = vec![0., 0., 1., 1.];
        let mut poles = Vec::new();
        for x in [0., 1.] {
            for y in [0., 1.] {
                poles.push(Point3::new(x, y, y - 0.5));
            }
        }
        let sheet = BSurface::new(1, 1, knots.clone(), knots, 2, 2, poles, None)?;
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let branch = PatchSection::new(&sheet, &plane, &[[0., 0.5], [1., 0.5]], &p)?;
        let mut store = GeomStore::new();
        let id = store.add_curve(Curve::PatchSection(Box::new(branch)))?;
        let pt = |x| Point3::new(x, 0.5, 0.);
        let chart = [pt(0.), pt(1.)];
        check_section(&store, id, chart, [pt(0.1), pt(0.9)], &p)?;
        assert!(check_section(&store, id, chart, [pt(0.9), pt(0.1)], &p).is_err());
        assert!(check_section(&store, id, chart, [pt(0.1), pt(1.1)], &p).is_err());
        Ok(())
    }

    #[test]
    fn complementary_trim_and_partial_ring_are_not_interchangeable() -> Result<()> {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);
        let ends = [Point3::new(1., 0., 0.), Point3::new(0., 1., 0.)];
        let limits = Limits {
            ends,
            full_period: false,
        };
        let vertex = |point| Vertex {
            point,
            tolerance: None,
        };
        let mut edge = Edge {
            start: Some(model.raw().insert_vertex(vertex(ends[0]))?),
            end: Some(model.raw().insert_vertex(vertex(ends[1]))?),
            curve: None,
            fins: Vec::new(),
            tolerance: None,
        };
        limits.check(&model, &edge, &p)?;
        std::mem::swap(&mut edge.start, &mut edge.end);
        assert!(limits.check(&model, &edge, &p).is_err());
        edge.start = None;
        edge.end = None;
        assert!(limits.check(&model, &edge, &p).is_err());
        Ok(())
    }
}
