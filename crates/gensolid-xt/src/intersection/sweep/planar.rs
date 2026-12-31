//! A transverse plane cuts each ruling once. Project the rational
//! profile's homogeneous poles along the sweep direction. A chart may
//! include terminal tangent extensions, but an actual edge cannot.
use super::*;
use gensolid_geom::{GeomStore, Plane};

pub(super) struct Edge<'a> {
    profile: &'a BCurve,
    ends: [Point3; 2],
    trim: Option<[f64; 2]>,
}

/// Require a single ordinary edge, possibly through one explicit trim.
/// No other consumer can need an unsupported part of the complete chart.
pub(super) fn edge<'a>(
    m: &BrepModel,
    id: BrepId,
    profile: &'a BCurve,
    p: &Precision,
) -> Result<Edge<'a>> {
    let mut trims = m
        .curves
        .iter()
        .filter(|c| matches!(c.kind, CurveKind::Trimmed { basis_curve, .. } if basis_curve == id));
    let trim = trims.next();
    let used = trim.map_or(id, |t| t.id);
    let procedural = m.surfaces.iter().any(|s| match s.kind {
        SurfaceKind::BlendedEdge { spine_curve: c, .. } | SurfaceKind::Spun { profile: c, .. } => {
            c == id || c == used
        }
        _ => false,
    });
    let pcurve = m.curves.iter().any(|c| match c.kind {
        CurveKind::SurfaceParametric {
            parameter_curve,
            original_curve,
            ..
        } => parameter_curve == id || original_curve == Some(id),
        _ => false,
    });
    if trims.next().is_some()
        || profile.range().periodic
        || indirect_use(m, used)
        || m.half_edges.iter().any(|f| f.curve == Some(id))
        || procedural
        || pcurve
    {
        return Err(unsupported());
    }
    let mut edges = m
        .edges
        .iter()
        .filter(|e| e.curve == Some(id) || e.curve == Some(used));
    let e = edges.next().ok_or_else(unsupported)?;
    if e.curve != Some(used) || edges.next().is_some() {
        return Err(unsupported());
    }
    let vertex = |id| {
        let v = m
            .vertices
            .iter()
            .find(|v| Some(v.id) == id)
            .ok_or_else(unsupported)?;
        let q = m
            .points
            .iter()
            .find(|q| q.id == v.point)
            .ok_or_else(unsupported)?
            .position;
        Ok(Point3::new(q.x, q.y, q.z))
    };
    let mut ends = [vertex(e.start_vertex)?, vertex(e.end_vertex)?];
    let primary = e.half_edges.first().ok_or_else(unsupported)?;
    let sense = m
        .half_edges
        .iter()
        .find(|f| f.id == *primary)
        .and_then(|f| f.sense.multiplier())
        .ok_or_else(unsupported)?;
    let basis = m
        .curves
        .iter()
        .find(|c| c.id == id)
        .and_then(|c| c.sense.multiplier())
        .ok_or_else(unsupported)?;
    if (sense
        * basis
        * trim
            .map_or(Some(1.), |c| c.sense.multiplier())
            .ok_or_else(unsupported)?)
    .is_sign_negative()
    {
        ends.reverse();
    }
    let trim = if let Some(c) = trim {
        let CurveKind::Trimmed {
            start_point: a,
            end_point: b,
            start_parameter: t,
            end_parameter: u,
            ..
        } = c.kind
        else {
            return Err(unsupported());
        };
        let mut points = [Point3::new(a.x, a.y, a.z), Point3::new(b.x, b.y, b.z)];
        let mut span = [t, u];
        if basis.is_sign_negative() {
            points.reverse();
            span.reverse();
        }
        if !increasing(span[0], span[1])
            || ends
                .iter()
                .zip(points)
                .any(|(x, y)| x.distance(y) > p.solver())
        {
            return Err(unsupported());
        }
        ends = points;
        Some(span)
    } else {
        None
    };
    Ok(Edge {
        profile,
        ends,
        trim,
    })
}

fn increasing(a: f64, b: f64) -> bool {
    (Interval::point(b) - Interval::point(a)).sign() == Some(Sign::Positive)
}

impl Edge<'_> {
    pub(super) fn section(
        &self,
        d: Vec3,
        plane: Plane,
        reverse: bool,
        chart: &[Point3],
        limits: [Point3; 2],
        p: &Precision,
    ) -> Result<BCurve> {
        if !(2..=4096).contains(&chart.len())
            || chart
                .iter()
                .chain(&limits)
                .chain(&self.ends)
                .any(|x| !x.is_finite())
            || chart[0].distance(limits[0]) > p.solver()
            || chart[chart.len() - 1].distance(limits[1]) > p.solver()
        {
            return Err(unsupported());
        }
        let f = plane.frame();
        let n = f.z();
        let denominator = dot(d, n);
        if (denominator.sqr() - Interval::point(p.angular()).sqr()).sign() != Some(Sign::Positive) {
            return Err(unsupported());
        }
        let points = self
            .profile
            .points()
            .iter()
            .map(|&q| q - d * ((q - f.origin()).dot(n) / d.dot(n)))
            .collect();
        let mut c = BCurve::new(
            self.profile.degree(),
            self.profile.knots().to_vec(),
            points,
            self.profile.weights().map(<[f64]>::to_vec),
        )?;
        // N × (Su × D) = (N.D) times the projected profile derivative.
        if reverse ^ (denominator.sign() == Some(Sign::Negative)) {
            c = c.reversed()?;
        }
        let range = c.range();
        let mut store = GeomStore::new();
        let id = store.add_curve(Curve::BCurve(c.clone()))?;
        let project = |q: Point3| -> Result<f64> {
            let r = store.project_to_curve(id, q, p)?;
            if r.distance > p.solver() {
                return Err(unsupported());
            }
            Ok(r.param)
        };
        let mut prev = None;
        let mut domain = [range.lo, range.hi];
        let mut extended = false;
        for (i, &q) in chart.iter().enumerate() {
            let t = match project(q) {
                Ok(t) => t,
                Err(_) if i == 0 || i + 1 == chart.len() => {
                    let t = if i == 0 { range.lo } else { range.hi };
                    let x = c.eval(t);
                    let v = q - x.point;
                    let tangent = x.d1.normalized(p.solver()).ok_or_else(unsupported)?
                        * if i == 0 { -1. } else { 1. };
                    if dot(v, tangent).sign() != Some(Sign::Positive)
                        || v.cross(tangent).length() > p.solver()
                    {
                        return Err(unsupported());
                    }
                    extended = true;
                    t
                }
                Err(e) => return Err(e),
            };
            if prev.is_some_and(|a| !increasing(a, t)) {
                return Err(unsupported());
            }
            if i == 0 {
                domain[0] = t;
            }
            domain[1] = t;
            prev = Some(t);
        }
        if !extended {
            return Err(unsupported());
        }
        // A stored vertex often lies exactly on an internal knot. Resolve
        // that equality geometrically before knot insertion, so numerical
        // projection cannot leave an artificial sliver of an adjacent span.
        let endpoint = |q: Point3| -> Result<f64> {
            let candidate = store.project_to_curve(id, q, p)?;
            let t = candidate.param;
            let knots = c.knots();
            let i = knots.partition_point(|&k| k < t);
            for k in [i.saturating_sub(1), i] {
                if let Some(&u) = knots.get(k)
                    && u >= range.lo
                    && u <= range.hi
                    && c.eval(u).point.distance(q) <= p.solver()
                {
                    return Ok(u);
                }
            }
            if candidate.distance > p.solver() {
                return Err(unsupported());
            }
            Ok(t)
        };
        let [a, b] = [endpoint(self.ends[0])?, endpoint(self.ends[1])?];
        if !increasing(a, b)
            || (increasing(a, domain[0]) && self.ends[0].distance(limits[0]) > p.solver())
            || (increasing(domain[1], b) && self.ends[1].distance(limits[1]) > p.solver())
        {
            return Err(unsupported());
        }
        let mut arc = c.trim([a, b])?;
        // Positive rational basis weights preserve strict monotonicity
        // of an ordered sequence of scalar controls. A common projection
        // gives one regular branch with no reversed or overlapping join.
        let chord = self.ends[1] - self.ends[0];
        if arc
            .points()
            .windows(2)
            .any(|q| dot(q[1] - q[0], chord).sign() != Some(Sign::Positive))
            || arc
                .knots()
                .windows(arc.degree() + 1)
                .any(|k| k[0] > a && k[0] < b && k[0] >= k[arc.degree()])
        {
            return Err(unsupported());
        }
        if let Some([lo, hi]) = self.trim {
            let knots = arc
                .knots()
                .iter()
                .map(|&t| {
                    if t <= a {
                        lo
                    } else if t >= b {
                        hi
                    } else {
                        lo + (hi - lo) * ((t - a) / (b - a))
                    }
                })
                .collect();
            arc = BCurve::new(
                arc.degree(),
                knots,
                arc.points().to_vec(),
                arc.weights().map(<[f64]>::to_vec),
            )?;
        }
        let r = arc.range();
        for (t, q) in [(r.lo, self.ends[0]), (r.hi, self.ends[1])] {
            if arc.eval(t).point.distance(q) > p.solver() {
                return Err(unsupported());
            }
        }
        Ok(arc)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_math::Frame;
    use proptest::prelude::*;

    const P: Precision = Precision::DEFAULT;

    fn profile(frame: Frame, size: f64, weight: f64) -> Result<BCurve> {
        let o = frame.origin() + frame.z() * size;
        let x = frame.x() * size;
        let y = frame.y() * size;
        BCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![o, o + (x + y) * 0.5, o + x],
            Some(vec![1., weight, 1.]),
        )
    }

    #[test]
    fn exterior_chart_is_not_an_edge_extension() -> Result<()> {
        let curve = profile(Frame::WORLD, 1., 1.)?;
        let plane = Plane::new(Frame::WORLD);
        let mut chart = [
            Point3::new(-0.2, -0.2, 0.),
            Point3::new(0.5, 0.25, 0.),
            Point3::new(1.2, -0.2, 0.),
        ];
        let edge = Edge {
            profile: &curve,
            ends: [Point3::ORIGIN, Point3::new(1., 0., 0.)],
            trim: None,
        };
        let run = |e: &Edge<'_>, d, reverse, points: &[Point3; 3]| {
            e.section(d, plane, reverse, points, [points[0], points[2]], &P)
        };
        let section = run(&edge, Vec3::Z, false, &chart)?;
        assert!(section.eval(0.).point.distance(Point3::ORIGIN) < P.solver());
        assert!(section.eval(1.).point.distance(edge.ends[1]) < P.solver());
        assert!(run(&edge, Vec3::Z, true, &chart).is_err());
        assert!(run(&edge, Vec3::X, false, &chart).is_err());
        let bad = Edge {
            ends: [chart[0], edge.ends[1]],
            ..edge
        };
        assert!(run(&bad, Vec3::Z, false, &chart).is_err());
        chart[0] = chart[0] + Vec3::Y * P.linear();
        assert!(run(&edge, Vec3::Z, false, &chart).is_err());
        Ok(())
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(24))]
        #[test]
        fn exact_rational_trim_preserves_weight_and_direction(
            origin in prop::array::uniform3(-2f64..2.),
            axis in prop::array::uniform3(0.1f64..1.),
            size in 0.1f64..3.,
            weight in 0.25f64..3.,
            reverse in any::<bool>(),
            t in 0f64..1.,
        ){
            let [x,y,z]=origin;
            let [a,b,c]=axis;
            let f=Frame::from_axis(Point3::new(x,y,z),Vec3::new(a,b,c),&P)?;
            let curve=profile(f,size,weight)?;
            let q=|u|curve.eval(u).point-f.z()*size;
            let mut chart=[q(0.)-curve.eval(0.).d1*0.1,q(0.5),q(1.)+curve.eval(1.).d1*0.1];
            let mut ends=[q(0.25),q(0.75)];
            if reverse {chart.reverse();ends.reverse();}
            let edge=Edge{profile:&curve,ends,trim:Some([2.,4.])};
            let c=edge.section(f.z(), Plane::new(f),reverse,&chart,[chart[0],chart[2]],&P)?;
            let u=if reverse {0.75-0.5*t}else{0.25+0.5*t};
            prop_assert!(c.eval(2.+2.*t).point.distance(q(u))<P.linear());
        }
    }
}
