//! Recover the common part of an XT carrier tube and its incident support
//! tubes. Only failing, transmitted spatial carriers without fin geometry are
//! candidates. The original carriers stay in the store. Each replacement
//! has its own ID and unchanged entity tolerances. Only a short circle
//! trim can change type, after the same-type attempts have failed.
use gensolid_check::{CheckOptions, FaultKind, Report, check_body};
use gensolid_core::{Error, Precision, Result, effective_tolerance};
use gensolid_geom::{
    BCurve, Circle, Curve, CurveId, Ellipse, Line, ParamRange, Surface, SurfaceId,
};
use gensolid_math::{Frame, Interval as I, Point3, Sign, Vec3};
use gensolid_topo::{BodyId, EdgeId, EntityRef, Model, VertexId};
use std::collections::{BTreeMap, BTreeSet, HashSet};
mod adjust;
mod certify;
mod joint;
mod local;
mod pivot;
#[cfg(test)]
mod tests;

fn unresolved() -> Error {
    Error::unimplemented("no certified XT carrier inside the original tube")
}

fn norm(a: Point3, b: Point3) -> f64 {
    [(a.x, b.x), (a.y, b.y), (a.z, b.z)]
        .into_iter()
        .fold(I::point(0.), |sum, (x, y)| {
            sum + (I::point(x) - I::point(y)).sqr()
        })
        .hi()
        .sqrt()
        .next_up()
}

fn strictly_less(a: f64, b: f64) -> bool {
    (I::point(b) - I::point(a)).sign() == Some(Sign::Positive)
}

/// Find a common translation by projection onto the local supporting slabs.
/// These directions are only proposals. No decision relies on the tangent
/// approximation or on the finite set of seeds.
#[derive(Default)]
struct Slabs(Vec<(Vec3, f64)>);

impl Slabs {
    fn add(&mut self, p: Point3, surfaces: &[SurfaceId], model: &Model) -> Result<()> {
        for &s in surfaces {
            let q = model.geom().project_to_surface(s, p, model.precision())?;
            let v = q.point - p;
            if let Some(dir) = v.normalized(0.) {
                self.0.push((dir, v.length()));
            }
        }
        Ok(())
    }

    fn translation(&self, radius: f64) -> Result<Vec3> {
        let peak = self.0.iter().map(|&(_, d)| d).fold(0., f64::max);
        if !strictly_less(peak * 0.5, radius) {
            return Err(unresolved());
        }
        let mut desired = (peak * 0.5).midpoint(radius);
        for _ in 0..5 {
            let mut shift = Vec3::ZERO;
            for _ in 0..24 {
                for &(dir, d) in &self.0 {
                    let offset = d - dir.dot(shift);
                    shift += dir * (offset - offset.clamp(-desired, desired));
                }
                let length = shift.length();
                if length > desired {
                    shift = shift * (desired / length);
                }
                if shift.is_finite()
                    && self
                        .0
                        .iter()
                        .all(|&(dir, d)| (d - dir.dot(shift)).abs() <= desired.next_up())
                {
                    return Ok(shift);
                }
            }
            desired = desired.midpoint(radius);
        }
        Err(unresolved())
    }
}

// Translation is exact for a straight edge. Bound any change caused by
// normalisation over the *finite* edge, rather than the supporting line.
fn check_line(a: &Line, b: &Line, range: ParamRange, radius: f64) -> Result<()> {
    let origin = norm(a.origin(), b.origin());
    let slope = norm(
        Point3::from_vec(a.direction()),
        Point3::from_vec(b.direction()),
    );
    let parameter = range.lo.abs().max(range.hi.abs());
    if !strictly_less(
        (I::point(origin) + I::point(slope) * I::point(parameter)).hi(),
        radius,
    ) {
        return Err(unresolved());
    }
    Ok(())
}

fn check_conic(a: &Frame, b: &Frame, radii: (f64, f64), radius: f64) -> Result<()> {
    let diff = |u: Vec3, v: Vec3| I::point(norm(Point3::from_vec(u), Point3::from_vec(v)));
    let bound = I::point(norm(a.origin(), b.origin()))
        + diff(a.x(), b.x()) * I::point(radii.0)
        + diff(a.y(), b.y()) * I::point(radii.1);
    if !strictly_less(bound.hi(), radius) {
        return Err(unresolved());
    }
    Ok(())
}

// Verify the actual stored translation, including any change from
// re-normalising a direction or frame. Positive rational basis functions
// form a partition of unity, so the largest control displacement bounds
// the distance between the two splines at every parameter.
fn translated(
    c: &Curve,
    shift: Vec3,
    range: ParamRange,
    radius: f64,
    p: &Precision,
) -> Result<Curve> {
    let frame = |f: &Frame| Frame::new(f.origin() + shift, f.z(), f.x(), p);
    match c {
        Curve::Line(l) => {
            let new = Line::new(l.origin() + shift, l.direction(), p)?;
            check_line(l, &new, range, radius)?;
            Ok(Curve::Line(new))
        }
        Curve::Circle(a) => {
            let f = frame(a.frame())?;
            check_conic(a.frame(), &f, (a.radius(), a.radius()), radius)?;
            Ok(Curve::Circle(Circle::new(f, a.radius(), p)?))
        }
        Curve::Ellipse(a) => {
            let f = frame(a.frame())?;
            check_conic(a.frame(), &f, a.radii(), radius)?;
            let (u, v) = a.radii();
            Ok(Curve::Ellipse(Ellipse::new(f, u, v, p)?))
        }
        Curve::BCurve(a) if !a.range().periodic => {
            let points = a.points().iter().map(|&v| v + shift).collect::<Vec<_>>();
            let b = adjust::within_tube(a, points, radius)?;
            // Adding the same offset to different numbers can round
            // differently and even collapse a very short control side.
            // A change confined to constant coordinates is a rigid shift.
            let components = |q: Point3| [q.x, q.y, q.z].map(|x| (x + 0.).to_bits());
            let origin = components(a.points()[0]);
            let rigid = (0..3).all(|k| {
                a.points().iter().all(|&q| components(q)[k] == origin[k])
                    || a.points()
                        .iter()
                        .zip(b.points())
                        .all(|(&q, &w)| components(q)[k] == components(w)[k])
            });
            if !rigid {
                adjust::orientation(a, &b)?;
            }
            Ok(Curve::BCurve(b))
        }
        _ => Err(unresolved()),
    }
}

fn span(model: &Model, id: EdgeId, curve: CurveId) -> Result<ParamRange> {
    let edge = model.edge(id)?;
    let domain = model.geom().curve_range(curve)?;
    let param = |v| {
        Ok::<_, Error>(
            model
                .geom()
                .project_to_curve(curve, model.vertex(v)?.point, model.precision())?
                .param,
        )
    };
    match (edge.start, edge.end) {
        (Some(a), Some(b)) => {
            let (lo, mut hi) = (param(a)?, param(b)?);
            if let Some(period) = domain.period()
                && (a == b || strictly_less(hi, lo))
            {
                hi += period;
            }
            if !strictly_less(lo, hi) {
                return Err(unresolved());
            }
            Ok(ParamRange::bounded(lo, hi))
        }
        (None, None) if domain.periodic => Ok(domain),
        _ => Err(unresolved()),
    }
}

fn supports(model: &Model, id: EdgeId) -> Result<Vec<SurfaceId>> {
    model
        .edge(id)?
        .fins
        .iter()
        .map(|&f| {
            let face = model.loop_(model.fin(f)?.owner)?.face;
            model.face(face)?.surface.ok_or_else(unresolved)
        })
        .collect()
}

fn vertices(
    model: &Model,
    bodies: &[BodyId],
    ids: &BTreeSet<VertexId>,
) -> Result<BTreeMap<VertexId, Point3>> {
    let mut neighbors = BTreeMap::<VertexId, BTreeSet<SurfaceId>>::new();
    if !ids.is_empty() {
        for &b in bodies {
            for id in model.body_edges(b)? {
                let edge = model.edge(id)?;
                for v in [edge.start, edge.end]
                    .into_iter()
                    .flatten()
                    .filter(|v| ids.contains(v))
                {
                    // A tolerant fin also constrains each vertex to the
                    // transmitted UV endpoints, independently of the nearest
                    // point on the shared edge. Preserve those anchors.
                    for &fin in &edge.fins {
                        if model.fin_geometry(fin)?.is_some() {
                            return Err(unresolved());
                        }
                    }
                    neighbors.entry(v).or_default().extend(supports(model, id)?);
                }
            }
        }
    }
    ids.iter()
        .map(|&id| {
            let vertex = model.vertex(id)?;
            let start = vertex.point;
            let tol = effective_tolerance(vertex.tolerance, model.precision());
            let sides: Vec<_> = neighbors
                .get(&id)
                .ok_or_else(unresolved)?
                .iter()
                .copied()
                .collect();
            let mut slabs = Slabs::default();
            slabs.add(start, &sides, model)?;
            let point = start + slabs.translation(tol)?;
            if !strictly_less(norm(start, point), tol) {
                return Err(unresolved());
            }
            for s in sides {
                let q = model
                    .geom()
                    .project_to_surface(s, point, model.precision())?
                    .point;
                if !strictly_less(norm(point, q), tol) {
                    return Err(unresolved());
                }
            }
            Ok((id, point))
        })
        .collect()
}

fn propose(model: &Model, id: EdgeId, adjust_poles: bool) -> Result<(Curve, ParamRange)> {
    let edge = model.edge(id)?;
    for &f in &edge.fins {
        if model.fin_geometry(f)?.is_some() {
            return Err(unresolved());
        }
    }
    let p = model.precision();
    let radius = effective_tolerance(edge.tolerance, p);
    let cid = edge.curve.ok_or_else(unresolved)?;
    let c = model.geom().curve(cid)?;
    let r = span(model, id, cid)?;
    let sides = supports(model, id)?;
    if adjust_poles && let Curve::BCurve(bc) = c {
        return Ok((adjust::poles(bc, model, &sides, r, radius)?, r));
    }
    let mut slabs = Slabs::default();
    const SEEDS: i32 = 32;
    let pivot = c.eval(r.lo.midpoint(r.hi)).point;
    let mut sites = Vec::new();
    for i in 0..=SEEDS {
        let t = if i == SEEDS {
            r.hi
        } else {
            r.lo + (r.hi - r.lo) * f64::from(i) / f64::from(SEEDS)
        };
        let q = c.eval(t).point;
        let start = slabs.0.len();
        slabs.add(q, &sides, model)?;
        if matches!(c, Curve::Circle(_) | Curve::Ellipse(_)) {
            sites.push((q - pivot, start..slabs.0.len()));
        }
    }
    match slabs.translation(radius) {
        Ok(shift) => Ok((translated(c, shift, r, radius, p)?, r)),
        Err(_) if !sites.is_empty() => {
            let candidate = pivot::propose(c, pivot, &slabs, &sites, radius, p)?;
            pivot::check(c, &candidate, r, radius)?;
            Ok((candidate, r))
        }
        Err(e) => Err(e),
    }
}

// Unwrap a possible seam crossing, then require each endpoint to remain
// on its original half of the directed interval. In particular a narrow
// arc cannot silently turn into its complementary arc or a full turn.
fn check_direction(before: ParamRange, after: ParamRange, domain: ParamRange) -> Result<()> {
    let shift = domain.period().map_or(0., |period| {
        ((before.lo - after.lo) / period).round() * period
    });
    let half = (I::point(before.hi) - I::point(before.lo)) * I::point(0.5);
    for (old, new) in [(before.lo, after.lo), (before.hi, after.hi)] {
        let change = I::point(new) + I::point(shift) - I::point(old);
        if !strictly_less(change.hi().abs().max(change.lo().abs()), half.lo()) {
            return Err(unresolved());
        }
    }
    Ok(())
}

/// Only accept a complete repair. Failed proposals leave the unmodified
/// model and its original diagnostic available to the caller.
pub(crate) fn try_reconcile(
    model: &mut Model,
    bodies: &[BodyId],
    reports: &[Report],
    eligible: &HashSet<EdgeId>,
    mut check_limits: impl FnMut(&Model) -> Result<()>,
) -> Result<Vec<Report>> {
    let mut edges = BTreeSet::new();
    let mut points = BTreeSet::new();
    for report in reports {
        if report.unchecked != 0 {
            return Err(unresolved());
        }
        for f in &report.faults {
            match (f.kind, f.entity) {
                (FaultKind::EdgeOffSurface, EntityRef::Edge(id)) if eligible.contains(&id) => {
                    edges.insert(id);
                }
                (FaultKind::VertexOffSurface, EntityRef::Vertex(id)) => {
                    points.insert(id);
                }
                _ => return Err(unresolved()),
            }
        }
    }
    let moves = vertices(model, bodies, &points)?;
    // A moved endpoint must preserve the directed span of *every*
    // incident edge, including a distinct, already valid short arc.
    let mut incident = Vec::new();
    if !moves.is_empty() {
        for &body in bodies {
            for id in model.body_edges(body)? {
                let edge = model.edge(id)?;
                if [edge.start, edge.end]
                    .into_iter()
                    .flatten()
                    .any(|v| moves.contains_key(&v))
                {
                    let cid = edge.curve.ok_or_else(unresolved)?;
                    incident.push((id, span(model, id, cid)?));
                }
            }
        }
    }
    let mut has_spline = false;
    let mut can_refine = false;
    for &id in &edges {
        let cid = model.edge(id)?.curve.ok_or_else(unresolved)?;
        match model.geom().curve(cid)? {
            Curve::BCurve(c) if !c.range().periodic => {
                has_spline = true;
                can_refine |= c.weights().is_none() && c.degree() <= 3;
            }
            Curve::Circle(_) => can_refine = true,
            _ => {}
        }
    }
    let mut attempt = |adjust_poles, local: bool| {
        let joint = local && !moves.is_empty();
        let mut selected = edges.clone();
        if joint {
            joint::include_incident(model, &mut selected, &incident, eligible)?;
        }
        let mut replacements = vec![];
        for &id in &selected {
            let (curve, before) = if joint {
                joint::propose(model, id)?
            } else if local {
                local::propose(model, id)?
            } else {
                propose(model, id, adjust_poles)?
            };
            replacements.push((id, curve, before));
        }
        model.transaction(|m| {
            for (&id, &point) in &moves {
                m.raw().vertex_mut(id)?.point = point;
            }
            for (id, curve, before) in replacements {
                let radius = effective_tolerance(m.edge(id)?.tolerance, m.precision());
                let old = m.edge(id)?.curve.ok_or_else(unresolved)?;
                let cid = m.raw().geom_mut().add_curve(curve)?;
                m.raw().edge_mut(id)?.curve = Some(cid);
                let after = span(m, id, cid)?;
                check_direction(before, after, m.geom().curve_range(cid)?)?;
                let mut checked_span = after;
                if let (Curve::Line(a), Curve::Line(b)) =
                    (m.geom().curve(old)?, m.geom().curve(cid)?)
                {
                    if joint {
                        checked_span =
                            ParamRange::bounded(before.lo.min(after.lo), before.hi.max(after.hi));
                        joint::check_line(a, b, checked_span, radius)?;
                    } else {
                        check_line(a, b, after, radius)?;
                    }
                } else if local && matches!(m.geom().curve(cid)?, Curve::BCurve(_)) {
                    local::check_limits(m, id, before, after)?;
                    // Include both original endpoints even if projecting a
                    // vertex placed the active trim just inside the spline.
                    checked_span =
                        ParamRange::bounded(before.lo.min(after.lo), before.hi.max(after.hi));
                } else if matches!(m.geom().curve(old)?, Curve::Circle(_) | Curve::Ellipse(_)) {
                    pivot::check(m.geom().curve(old)?, m.geom().curve(cid)?, after, radius)?;
                }
                for sid in supports(m, id)? {
                    certify::whole(m.geom(), cid, checked_span, sid, radius, m.precision())?;
                }
            }
            for &(id, before) in &incident {
                // Replaced carriers have already been proved above.
                if selected.contains(&id) {
                    continue;
                }
                check_incident(m, id, before)?;
            }
            check_limits(m)?;
            let checked = bodies
                .iter()
                .map(|&body| check_body(m, body, &CheckOptions::default()))
                .collect::<Result<Vec<_>>>()?;
            if !checked.iter().all(Report::is_valid) {
                return Err(unresolved());
            }
            Ok(checked)
        })
    };
    // First keep every shape rigid. Retry only a rejected model with
    // splines, using the same transaction, trim and body checks.
    let mut result = attempt(false, false);
    if has_spline && result.is_err() {
        result = attempt(true, false);
    }
    // Jointly certify local corrections and all edges incident to a
    // displaced vertex, including those missed by interior sampling.
    if result.is_err() && (can_refine || !moves.is_empty()) {
        return attempt(false, true);
    }
    result
}

// Moving a vertex may extend the effective interval of a different edge.
// Recheck the entire changed interval, including its newly exposed ends.
// Fin correspondences are tied to a particular interval. Leave those and
// periodic spline seams alone unless both parameters stayed unchanged.
fn check_incident(model: &Model, id: EdgeId, before: ParamRange) -> Result<()> {
    let edge = model.edge(id)?;
    let cid = edge.curve.ok_or_else(unresolved)?;
    let after = span(model, id, cid)?;
    if before.lo.to_bits() == after.lo.to_bits() && before.hi.to_bits() == after.hi.to_bits() {
        return Ok(());
    }
    let geom = model.geom();
    check_direction(before, after, geom.curve_range(cid)?)?;
    for &fin in &edge.fins {
        if model.fin_geometry(fin)?.is_some() {
            return Err(unresolved());
        }
    }
    if matches!(geom.curve(cid)?, Curve::BCurve(c) if c.range().periodic) {
        return Err(unresolved());
    }
    let p = model.precision();
    let radius = effective_tolerance(edge.tolerance, p);
    for sid in supports(model, id)? {
        certify::whole(geom, cid, after, sid, radius, p)?;
    }
    Ok(())
}
