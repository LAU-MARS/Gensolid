//! A finite edge on a displaced patch. A closed construction chart can
//! continue outside a finite support. Only restrict it when one directed
//! edge is its sole consumer. All witnesses between its two brackets must
//! lie on the same certified, oriented graph.
use super::{dot, unsupported};
use gensolid_core::{Precision, Result};
use gensolid_geom::{Curve, GeomStore, NormalOffset, PatchSection, Surface};
use gensolid_math::{Interval as I, Point3, Sign};
use parasolid_core::brep::{BrepModel, CurveGeometry, CurveKind, SurfaceKind, Vector3};

fn point(q: Vector3) -> Point3 {
    Point3::new(q.x, q.y, q.z)
}

fn edge_limits(model: &BrepModel, basis: &CurveGeometry) -> Result<[Point3; 2]> {
    let id = basis.id;
    let mut trims = model
        .curves
        .iter()
        .filter(|c| matches!(c.kind, CurveKind::Trimmed{basis_curve,..} if basis_curve == id));
    let trim = trims.next();
    let used = trim.map_or(id, |c| c.id);
    if trims.next().is_some()
        || model
            .half_edges
            .iter()
            .any(|e| e.curve.is_some_and(|c| c == id || c == used))
        || model.surfaces.iter().any(|s| match s.kind {
            SurfaceKind::BlendedEdge { spine_curve: c, .. }
            | SurfaceKind::Spun { profile: c, .. } => c == id || c == used,
            _ => false,
        })
        || model.curves.iter().any(|c| match c.kind {
            CurveKind::Trimmed { basis_curve, .. } => used != id && basis_curve == used,
            CurveKind::SurfaceParametric {
                parameter_curve,
                original_curve,
                ..
            } => [id, used]
                .iter()
                .any(|&i| parameter_curve == i || original_curve == Some(i)),
            _ => false,
        })
    {
        return Err(unsupported());
    }
    let mut edges = model
        .edges
        .iter()
        .filter(|e| e.curve == Some(id) || e.curve == Some(used));
    let edge = edges.next().ok_or_else(unsupported)?;
    if edges.next().is_some() || edge.curve != Some(used) {
        return Err(unsupported());
    }
    let sense = basis.sense.multiplier().ok_or_else(unsupported)?;
    if let Some(trim) = trim {
        let CurveKind::Trimmed {
            start_point,
            end_point,
            ..
        } = trim.kind
        else {
            return Err(unsupported());
        };
        let mut ends = [point(start_point), point(end_point)];
        if sense.is_sign_negative() {
            ends.reverse();
        }
        return Ok(ends);
    }
    let primary = edge.half_edges.first().ok_or_else(unsupported)?;
    let fin = model
        .half_edges
        .iter()
        .find(|e| e.id == *primary)
        .ok_or_else(unsupported)?;
    let vertex = |v| {
        let v = model
            .vertices
            .iter()
            .find(|x| Some(x.id) == v)
            .ok_or_else(unsupported)?;
        let p = model
            .points
            .iter()
            .find(|q| q.id == v.point)
            .ok_or_else(unsupported)?;
        Ok(point(p.position))
    };
    let mut ends = [vertex(edge.start_vertex)?, vertex(edge.end_vertex)?];
    if (sense * fin.sense.multiplier().ok_or_else(unsupported)?).is_sign_negative() {
        ends.reverse();
    }
    Ok(ends)
}

pub(super) fn edge(
    model: &BrepModel,
    basis: &CurveGeometry,
    pair: &[Surface; 2],
    orientation: f64,
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    let (sheet, cut, sense) = match pair {
        [Surface::Offset(a), b] => (a, b, orientation),
        [b, Surface::Offset(a)] => (a, b, -orientation),
        _ => return Err(unsupported()),
    };
    if let Surface::Cylinder(c) = cut
        && sheet.direction().is_some()
        && super::sweep::construction_only(model, basis.id)
        && (2..=4096).contains(&chart.len())
        && chart[0].distance(limits[0]) <= p.solver()
        && chart[chart.len() - 1].distance(limits[1]) <= p.solver()
    {
        let section = PatchSection::extrusion_cylinder(sheet, *c, sense, chart, p)?;
        return Ok(Curve::PatchSection(Box::new(section)));
    }
    let ends = edge_limits(model, basis)?;
    if !(2..=4096).contains(&chart.len())
        || chart
            .iter()
            .chain(&limits)
            .chain(&ends)
            .any(|q| !q.is_finite())
        || chart[0].distance(limits[0]) > p.linear()
        || chart[chart.len() - 1].distance(limits[1]) > p.linear()
        || ends[0].distance(ends[1]) <= p.linear()
    {
        return Err(unsupported());
    }
    let closed = limits[0] == limits[1];
    // The two samples at a shared limit may have been rounded
    // independently. Use the transmitted limit once, after checking
    // both witnesses against it at solver precision.
    let mut joined;
    let chart = if closed && chart[0] != chart[chart.len() - 1] {
        let last = chart.len() - 1;
        if chart[0].distance(limits[0]) > p.solver() || chart[last].distance(limits[1]) > p.solver()
        {
            return Err(unsupported());
        }
        joined = chart.to_vec();
        joined[0] = limits[0];
        joined[last] = limits[1];
        &joined
    } else {
        chart
    };
    let points = witnesses(sheet, chart, closed, ends, p)?;
    solve(sheet, cut, sense, &points, p)
}

// The nearest chart point alone is not sufficient: an adjacent turn can
// be closer. Require a unique *bracketing* interval of the support
// coordinate, with both endpoints incident on the sheet.
fn witnesses(
    s: &NormalOffset,
    chart: &[Point3],
    closed: bool,
    ends: [Point3; 2],
    p: &Precision,
) -> Result<Vec<Point3>> {
    let project = |q| {
        let a = s.project(q, p)?;
        if !a.distance.is_finite() || a.distance > p.linear() {
            return Err(unsupported());
        }
        Ok([a.u, a.v])
    };
    let a = project(ends[0])?;
    let b = project(ends[1])?;
    let (u, v) = s.ranges();
    let du = (a[0] - b[0]).abs() / (u.hi - u.lo);
    let dv = (a[1] - b[1]).abs() / (v.hi - v.lo);
    let axis = usize::from(dv.total_cmp(&du).is_gt());
    let direction = (I::point(b[axis]) - I::point(a[axis]))
        .sign()
        .ok_or_else(unsupported)?;
    if direction == Sign::Zero {
        return Err(unsupported());
    }
    let bracket = |q: Point3, t: f64, start: bool| {
        let mut result = None;
        for (i, pair) in chart.windows(2).enumerate() {
            let [x, y] = [pair[0], pair[1]];
            let chord = x.distance(y);
            if x.distance(q).max(y.distance(q)) > chord + p.linear() {
                continue;
            }
            let (Ok(l), Ok(r)) = (project(x), project(y)) else {
                continue;
            };
            if (I::point(r[axis]) - I::point(l[axis])).sign() != Some(direction) {
                continue;
            }
            let at_left = x.distance(q) <= p.linear();
            let at_right = y.distance(q) <= p.linear();
            if at_left || at_right {
                if start != at_left {
                    continue;
                }
            } else if (I::point(t) - I::point(l[axis])).sign() != Some(direction)
                || (I::point(r[axis]) - I::point(t)).sign() != Some(direction)
            {
                continue;
            }
            if result.replace(i).is_some() {
                return Err(unsupported());
            }
        }
        result.ok_or_else(unsupported)
    };
    let first = bracket(ends[0], a[axis], true)?;
    let last = bracket(ends[1], b[axis], false)?;
    let mut points = vec![ends[0]];
    if first < last {
        points.extend_from_slice(&chart[first + 1..=last]);
    } else if closed && first > last {
        points.extend_from_slice(&chart[first + 1..chart.len() - 1]);
        points.extend_from_slice(&chart[..=last]);
    } else {
        return Err(unsupported());
    }
    points.push(ends[1]);
    Ok(points)
}

fn solve(
    sheet: &NormalOffset,
    cut: &Surface,
    orientation: f64,
    chart: &[Point3],
    p: &Precision,
) -> Result<Curve> {
    let mut store = GeomStore::new();
    let id = store.add_surface(cut.clone())?;
    let mut tangents = Vec::with_capacity(chart.len());
    let mut uv = Vec::with_capacity(chart.len());
    let mut both = Vec::with_capacity(chart.len());
    for &q in chart {
        let a = sheet.project(q, p)?;
        let b = store.project_to_surface(id, q, p)?;
        if a.distance > p.linear() || b.distance > p.linear() {
            return Err(unsupported());
        }
        let na = sheet.eval(a.u, a.v).normal(p).ok_or_else(unsupported)?;
        let nb = store
            .eval_surface(id, b.u, b.v)?
            .normal(p)
            .ok_or_else(unsupported)?;
        let tangent = na
            .cross(nb)
            .normalized(p.angular())
            .ok_or_else(unsupported)?;
        tangents.push(tangent * orientation);
        uv.push([a.u, a.v]);
        both.push([a.u, a.v, b.u, b.v]);
    }
    let section = match cut {
        Surface::Cylinder(c) => PatchSection::offset_cylinder(sheet, *c, &uv, p)?,
        Surface::Offset(b) => PatchSection::between_offsets(sheet, b, &both, p)?,
        _ => return Err(unsupported()),
    };
    for ((&point, tangent), [u, v]) in chart.iter().zip(tangents).zip(uv) {
        let d = section.eval(section.parameter(u, v));
        if !d.point.is_finite()
            || d.point.distance(point) > p.linear()
            || dot(d.d1, tangent).sign() != Some(Sign::Positive)
        {
            return Err(unsupported());
        }
    }
    Ok(Curve::PatchSection(Box::new(section)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_geom::{BSurface, Cylinder};
    use gensolid_math::Frame;

    #[test]
    fn finite_arc_crosses_the_chart_seam_once() -> Result<()> {
        let p = Precision::DEFAULT;
        let knots = vec![0., 0., 1., 1.];
        let grid = BSurface::new(
            1,
            1,
            knots.clone(),
            knots,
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
        let s = NormalOffset::new(grid, 0.25, &p)?;
        let cut = Surface::Cylinder(Cylinder::new(Frame::WORLD, 1., &p)?);
        let q = |u: f64| Point3::new(u, (1. - u * u).sqrt(), 0.25);
        let chart = [0.5, 0.7, 0.9, 0.1, 0.3, 0.5].map(q);
        let ends = [q(0.2), q(0.8)];
        let arc = witnesses(&s, &chart, true, ends, &p)?;
        assert_eq!(arc, vec![ends[0], q(0.3), q(0.5), q(0.7), ends[1]]);
        let c = solve(&s, &cut, -1., &arc, &p)?;
        assert!(c.eval(c.range().lo).point.distance(ends[0]) < p.solver());
        assert!(c.eval(c.range().hi).point.distance(ends[1]) < p.solver());
        assert!(solve(&s, &cut, 1., &arc, &p).is_err());
        assert!(witnesses(&s, &chart, false, ends, &p).is_err());
        let mut twice = chart.to_vec();
        twice.extend_from_slice(&chart[1..]);
        assert!(witnesses(&s, &twice, true, ends, &p).is_err());
        let mut wrong = arc;
        wrong[2] = Point3::new(0.5, 0.5, 0.25);
        assert!(solve(&s, &cut, -1., &wrong, &p).is_err());
        Ok(())
    }
}
