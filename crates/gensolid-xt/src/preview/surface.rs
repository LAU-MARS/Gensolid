//! Display-only surface coordinates for trimming XT faces. Face and carrier
//! orientation are handled by the loop reader, separately from this evaluator.

use super::{
    Nodes, V, chart_values, field, frame, link, negative, patch, point, scalar, spline, wraps, xyz,
};
use gensolid_core::Precision;
use gensolid_geom::{
    Circle, Curve, Ellipse, GeomStore, Line, ParamRange, Spun, Surface, SurfaceDerivs, SurfaceId,
    Swept,
};
use gensolid_math::{Frame, Point2, Point3, Vec3};
use parasolid_core::RawNode;
use std::f64::consts::TAU;

/// Unoriented surface geometry, expressed in source units.
#[derive(Clone, Debug)]
pub enum SurfaceHint {
    /// Plane in its local frame.
    Plane(Frame),
    /// Cylinder with radius.
    Cylinder(Frame, f64),
    /// Cone with reference radius and signed slope.
    Cone(Frame, f64, f64),
    /// Sphere with radius.
    Sphere(Frame, f64),
    /// Torus with signed major radius and positive minor radius.
    Torus(Frame, f64, f64),
    /// Constant-radius rolling ball or cliff-edge blend.
    Blend(Box<Blend>),
    /// Linear extrusion, surface of revolution, or NURBS patch.
    Parametric(Box<Parametric>),
    /// Signed distance along the basis surface normal.
    Offset(Box<SurfaceHint>, f64),
    /// Unsupported or incomplete declaration. Retains the original XT type.
    Unknown(u16),
}

/// Display-only geometry with its own profile and parameter intervals.
#[derive(Clone)]
pub struct Parametric {
    store: GeomStore,
    id: SurfaceId,
    kind: u16,
    ranges: [ParamRange; 2],
    seeds: Vec<(Point2, Point3)>,
}

impl std::fmt::Debug for Parametric {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Parametric")
            .field("kind", &self.kind)
            .field("ranges", &self.ranges)
            .finish_non_exhaustive()
    }
}

fn curve(nodes: &Nodes<'_>, c: &RawNode) -> Option<Curve> {
    let p = &Precision::DEFAULT;
    let circle_frame = || frame(c, "center", "normal");
    Some(match c.node_type {
        30 => Curve::Line(Line::new(xyz(c, "origin")?, xyz(c, "tangent")?.to_vec(), p).ok()?),
        31 => Curve::Circle(Circle::new(circle_frame()?, scalar(c, "radius")?, p).ok()?),
        32 => Curve::Ellipse(
            Ellipse::new(
                circle_frame()?,
                scalar(c, "major_radius")?,
                scalar(c, "minor_radius")?,
                p,
            )
            .ok()?,
        ),
        134 => Curve::BCurve(spline(nodes, c, 3)?),
        _ => return None,
    })
}

impl Parametric {
    fn read(nodes: &Nodes<'_>, s: &RawNode) -> Option<Self> {
        let mut store = GeomStore::new();
        let p = &Precision::DEFAULT;
        let (geom, periodic) = match s.node_type {
            67 | 68 => {
                let generator = link(nodes, s, "profile_curve")?;
                let profile = store.add_curve(curve(nodes, generator)?).ok()?;
                let geom = if s.node_type == 67 {
                    Surface::Swept(
                        Swept::new(profile, xyz(s, "sweep_direction")?.to_vec(), p).ok()?,
                    )
                } else {
                    Surface::Spun(
                        Spun::new(
                            profile,
                            xyz(s, "axis_origin")?,
                            xyz(s, "axis_direction")?.to_vec(),
                            p,
                        )
                        .ok()?,
                    )
                };
                (geom, [wraps(nodes, generator), false])
            }
            124 => {
                let nurbs = link(nodes, s, "nurbs_ref")?;
                let periodic = ["u", "v"].map(|axis| {
                    ["periodic", "closed"].iter().any(|suffix| {
                        matches!(
                            field(nurbs, &format!("{axis}_{suffix}")),
                            Some([V::Logical(true)])
                        )
                    })
                });
                (Surface::BSurface(patch(nodes, s)?), periodic)
            }
            _ => return None,
        };
        Self::new(store, geom, s.node_type, periodic)
    }

    fn new(mut store: GeomStore, geom: Surface, kind: u16, periodic: [bool; 2]) -> Option<Self> {
        let id = store.add_surface(geom).ok()?;
        let (mut u, mut v) = store.surface_ranges(id).ok()?;
        u.periodic |= periodic[0];
        v.periodic |= periodic[1];
        let mut parametric = Self {
            store,
            id,
            kind,
            ranges: [u, v],
            seeds: Vec::new(),
        };
        // The same carrier receives every sample from every trimming loop.
        // Reuse starting values, refining with exact surface derivatives;
        // these samples never become surface points in the returned display.
        if u.is_bounded() {
            let uniform = |range: ParamRange, n: usize| {
                (0..=n)
                    .map(|i| range.lo + (range.hi - range.lo) * i as f64 / n as f64)
                    .collect::<Vec<_>>()
            };
            let (us, vs) = if let Surface::BSurface(bs) = parametric.store.surface(id).ok()? {
                // A long helical patch may wrap hundreds of times in one
                // parameter while remaining linear in the other direction.
                let (ku, kv) = bs.knots();
                let axis = |range: ParamRange, knots: &[f64]| {
                    let mut values = uniform(range, 6);
                    for pair in knots.windows(2) {
                        let (lo, hi) = (pair[0].max(range.lo), pair[1].min(range.hi));
                        if lo < hi {
                            values.extend([lo, lo.midpoint(hi)]);
                        }
                    }
                    values.sort_unstable_by(f64::total_cmp);
                    values.dedup();
                    values
                };
                let (a, b) = (axis(u, ku), axis(v, kv));
                if a.len().saturating_mul(b.len()) <= 8192 {
                    (a, b)
                } else {
                    let nu =
                        ((8192. * a.len() as f64 / b.len() as f64).sqrt() as usize).clamp(8, 1024);
                    (uniform(u, nu), uniform(v, 8192 / nu))
                }
            } else {
                (uniform(u, 48), vec![0.])
            };
            for a in us {
                for &b in &vs {
                    let uv = Point2::new(a, b);
                    if let Some(d) = parametric.eval(uv) {
                        parametric.seeds.push((uv, d.point));
                    }
                }
            }
        }
        Some(parametric)
    }

    fn eval(&self, uv: Point2) -> Option<SurfaceDerivs> {
        let [u, v] = self.ranges;
        self.store
            .eval_surface(self.id, u.normalize(uv.x), v.normalize(uv.y))
            .ok()
    }

    fn project(&self, p: Point3) -> Option<Point2> {
        let carrier = self.store.surface(self.id).ok()?;
        let mut candidates = [(f64::INFINITY, Point2::new(0., 0.)); 4];
        let mut remember = |uv: Point2, distance: f64| {
            if let Some(i) = candidates.iter().position(|(d, _)| *d > distance) {
                candidates[i..].rotate_right(1);
                candidates[i] = (distance, uv);
            }
        };
        match carrier {
            Surface::Swept(s) => {
                for &(uv, q) in &self.seeds {
                    let v = (p - q).dot(s.direction);
                    remember(
                        Point2::new(uv.x, v),
                        (p - q - s.direction * v).length_squared(),
                    );
                }
            }
            Surface::Spun(s) => {
                let axis = s.axis_direction;
                let split = |q: Point3| {
                    let d = q - s.axis_origin;
                    let h = d.dot(axis);
                    (d - axis * h, h)
                };
                let (r, z) = split(p);
                let mut seed = |u: f64, q: Point3| {
                    let (radial, h) = split(q);
                    let v = axis.dot(radial.cross(r)).atan2(radial.dot(r));
                    let d = radial.length() - r.length();
                    remember(Point2::new(u, v), d * d + (h - z) * (h - z));
                };
                if let Curve::Line(line) = self.store.curve(s.profile).ok()? {
                    // An unbounded, skew generator can produce a hyperboloid.
                    // Seed both sides of its waist as well as the measured height.
                    let (q, h) = split(line.origin());
                    let dz = line.direction().dot(axis);
                    let dr = line.direction() - axis * dz;
                    if dz.abs() > Precision::DEFAULT.angular() {
                        let u = (z - h) / dz;
                        seed(u, line.eval(u).point);
                    }
                    if dr.length() > Precision::DEFAULT.angular() {
                        let center = -q.dot(dr) / dr.length_squared();
                        let delta = ((r.length_squared() - (q + dr * center).length_squared())
                            .max(0.)
                            / dr.length_squared())
                        .sqrt();
                        for u in [center - delta, center + delta] {
                            seed(u, line.eval(u).point);
                        }
                    }
                } else {
                    for &(uv, q) in &self.seeds {
                        seed(uv.x, q);
                    }
                }
            }
            _ => {
                for &(uv, q) in &self.seeds {
                    remember(uv, (p - q).length_squared());
                }
            }
        }
        let mut best = None;
        for (d, uv) in candidates {
            if !d.is_finite() {
                break;
            }
            if let Some((uv, distance)) = self.refine(p, uv) {
                if distance <= Precision::DEFAULT.linear() {
                    return Some(uv);
                }
                if best.is_none_or(|(_, previous)| distance < previous) {
                    best = Some((uv, distance));
                }
            }
        }
        best.map(|(uv, _)| uv).or_else(|| {
            let uv = self
                .store
                .project_to_surface(self.id, p, &Precision::DEFAULT)
                .ok()?;
            Some(Point2::new(uv.u, uv.v))
        })
    }

    /// Damped least-squares inversion, accepting a stationary projection or
    /// an active domain boundary, never an unconverged initial grid sample.
    fn refine(&self, p: Point3, mut uv: Point2) -> Option<(Point2, f64)> {
        let tol = Precision::DEFAULT;
        let [u, v] = self.ranges;
        uv = Point2::new(u.normalize(uv.x), v.normalize(uv.y));
        for _ in 0..32 {
            let d = self.eval(uv)?;
            let r = p - d.point;
            let distance = r.length();
            if distance <= tol.solver() {
                return Some((uv, distance));
            }
            let tangent = |dir: Vec3, t: f64, range: ParamRange| {
                let unit = dir.normalized(tol.solver())?;
                let g = r.dot(unit);
                (range.periodic || !((t <= range.lo && g < 0.) || (t >= range.hi && g > 0.)))
                    .then_some((unit, g))
            };
            let a = tangent(d.du, uv.x, u);
            let b = tangent(d.dv, uv.y, v);
            let (gu, gv) = (a.map_or(0., |(_, g)| g), b.map_or(0., |(_, g)| g));
            if gu.abs().max(gv.abs()) <= tol.solver() {
                return Some((uv, distance));
            }
            let c = a.zip(b).map_or(0., |((x, _), (y, _))| x.dot(y));
            let det = 1. - c * c;
            let (du, dv) = if det > tol.angular() {
                ((gu - c * gv) / det, (gv - c * gu) / det)
            } else {
                (gu, gv)
            };
            let du = du / d.du.length().max(tol.solver());
            let dv = dv / d.dv.length().max(tol.solver());
            let mut scale = 1.;
            let mut next = None;
            for _ in 0..20 {
                let xy = Point2::new(
                    u.normalize(uv.x + du * scale),
                    v.normalize(uv.y + dv * scale),
                );
                if p.distance(self.eval(xy)?.point) < distance {
                    next = Some(xy);
                    break;
                }
                scale *= 0.5;
            }
            uv = next?;
        }
        None
    }
}

/// The circular sections of a constant-radius blend. The preview uses an
/// angle about the spine instead of XT's fraction of the contact arc.
/// Analytic and spline spines are evaluated directly. For an intersection
/// spine the XT chart fixes the branch and its samples anchor a display
/// interpolant, refined against the supports when both are available.
#[derive(Clone, Debug)]
pub struct Blend {
    radius: f64,
    sense: f64,
    range: ParamRange,
    spine: Option<Curve>,
    sections: Vec<(f64, Frame)>,
}

struct Support {
    surface: SurfaceHint,
    offset: f64,
}

fn supports(nodes: &Nodes<'_>, s: &RawNode, depth: usize) -> Option<[Support; 2]> {
    let [V::PointerIndex(a), V::PointerIndex(b)] = field(s, "support_surfaces")? else {
        return None;
    };
    let [V::Double(Some(x)), V::Double(Some(y))] = field(s, "offsets")? else {
        return None;
    };
    let carrier = |id: &u32, offset: f64| {
        let n = nodes.get(id)?;
        let surface = if n.node_type == 56 {
            SurfaceHint::Blend(Box::new(Blend::read(nodes, n, depth.checked_sub(1)?)?))
        } else {
            read(nodes, n)?
        };
        Some(Support {
            surface,
            offset: if negative(n) { -offset } else { offset },
        })
    };
    Some([carrier(a, *x)?, carrier(b, *y)?])
}

fn contact(s: &Support, center: Point3, r: f64) -> Option<(Vec3, f64)> {
    let uv = s.surface.project(center)?;
    if let Some((q, n)) = s.surface.point_normal(uv) {
        // A chart chord may cross a supporting surface. The signed XT offset
        // keeps the numerical solve on the original side of that surface.
        let direction = n * (-s.offset.signum());
        return Some((direction, (q - center).dot(direction) - r));
    }
    let q = s.surface.eval(uv)?;
    let delta = q - center;
    Some((
        delta.normalized(Precision::DEFAULT.solver())?,
        delta.length() - r,
    ))
}

// Locally intersect the two equal-distance constraints. The nearest solution
// to a chord point stays on the transmitted branch. Reject a large move.
fn refine_center(s: &[Support; 2], r: f64, seed: Point3, limit: f64) -> Option<(Point3, Vec3)> {
    let mut p = seed;
    let tol = Precision::DEFAULT;
    for _ in 0..8 {
        let (a, x) = contact(&s[0], p, r)?;
        let (b, y) = contact(&s[1], p, r)?;
        let cosine = a.dot(b);
        let det = 1. - cosine * cosine;
        if det <= tol.angular() {
            return None;
        }
        if x.abs().max(y.abs()) <= tol.solver() {
            return Some((p, a.cross(b).normalized(tol.angular())?));
        }
        p = p + (a * (x - cosine * y) + b * (y - cosine * x)) / det;
        if p.distance(seed) > limit {
            return None;
        }
    }
    None
}

impl Blend {
    fn read(nodes: &Nodes<'_>, s: &RawNode, depth: usize) -> Option<Self> {
        let tol = Precision::DEFAULT;
        if !matches!(field(s, "blend_kind")?, [V::Character(b'R' | b'E')]) {
            return None;
        }
        let [V::Double(Some(a)), V::Double(Some(b))] = field(s, "offsets")? else {
            return None;
        };
        let radius = a.abs();
        if !radius.is_finite() || !b.is_finite() || (radius - b.abs()).abs() > tol.linear() {
            return None;
        }
        // A zero-radius blend may only serve as the edge carrier of a cliff.
        if radius <= tol.linear() && depth == 2 {
            return None;
        }
        let c = link(nodes, s, "spine_curve")?;
        let sides = if radius > tol.linear() {
            supports(nodes, s, depth)
        } else {
            None
        };
        let mut data = Vec::new();
        let (spine, range) = if c.node_type == 38 {
            let values = chart_values(nodes, c)?;
            if values.len() > 4096 {
                return None;
            }
            let mut pts = values.iter().map(point).collect::<Option<Vec<_>>>()?;
            // At a singular terminator the chart stops at a branch point.
            // Include the transmitted terminator only for this same branch.
            for (key, first) in [("start_limit", true), ("end_limit", false)] {
                let Some(limit) = link(nodes, c, key) else {
                    continue;
                };
                if !matches!(field(limit, "limit_kind"), Some([V::Character(b'T')])) {
                    continue;
                }
                let [tip, branch] = field(limit, "limit_positions")? else {
                    return None;
                };
                let adjacent = if first { pts.first()? } else { pts.last()? };
                if adjacent.distance(point(branch)?) <= tol.linear() {
                    if first {
                        pts.insert(0, point(tip)?);
                    } else {
                        pts.push(point(tip)?);
                    }
                }
            }
            pts.dedup_by(|a, b| a.distance(*b) <= tol.solver());
            if pts.len() < 2 {
                return None;
            }
            let periodic = pts.first()?.distance(*pts.last()?) <= tol.linear();
            for (i, pair) in pts.windows(2).enumerate() {
                let (start, end) = (pair[0], pair[1]);
                let delta = end - start;
                let length = delta.length();
                let direction = delta.normalized(tol.solver())?;
                let prev = i
                    .checked_sub(1)
                    .and_then(|j| pts.get(j))
                    .or_else(|| periodic.then(|| &pts[pts.len() - 2]));
                let next = pts.get(i + 2).or_else(|| periodic.then(|| &pts[1]));
                let average =
                    |v: Vec3| (v.normalized(tol.solver())? + direction).normalized(tol.angular());
                let mut section = |p, fallback: Vec3, subdivision| {
                    let refined = sides
                        .as_ref()
                        .and_then(|ss| refine_center(ss, radius, p, length * 0.5));
                    if let Some((q, t)) = refined {
                        let tangent = if t.dot(direction) < 0. { -t } else { t };
                        data.push((0., if subdivision { q } else { p }, tangent));
                    } else if !subdivision {
                        data.push((0., p, fallback));
                    }
                };
                section(
                    start,
                    prev.and_then(|q| average(start - *q)).unwrap_or(direction),
                    false,
                );
                for j in 1..8 {
                    let fraction = j as f64 / 8.;
                    section(start + delta * fraction, direction, true);
                }
                if i + 2 == pts.len() {
                    section(
                        end,
                        next.and_then(|q| average(*q - end)).unwrap_or(direction),
                        false,
                    );
                }
            }
            // Use actual refined chord lengths for the Hermite velocities,
            // as offset correction can change the spacing of adjacent points.
            let mut length = 0.;
            let mut last = None;
            for (u, p, _) in &mut data {
                if let Some(q) = last {
                    let next = length + p.distance(q);
                    if !next.is_finite() || next <= length {
                        return None;
                    }
                    length = next;
                }
                *u = length;
                last = Some(*p);
            }
            (
                None,
                ParamRange {
                    lo: 0.,
                    hi: length,
                    periodic,
                },
            )
        } else {
            let spine = curve(nodes, c)?;
            let mut range = spine.range();
            if !range.is_bounded() {
                return None;
            }
            range.periodic |= wraps(nodes, c);
            for i in 0..=64 {
                let t = range.lo + (range.hi - range.lo) * i as f64 / 64.;
                let d = spine.eval(t);
                data.push((t, d.point, d.d1.normalized(tol.solver())?));
            }
            (Some(spine), range)
        };
        let mut sections = Vec::with_capacity(data.len());
        let mut previous = None::<Frame>;
        for (u, p, t) in data {
            let f = if let Some(last) = previous {
                Frame::new(p, t, last.x(), &tol)
                    .ok()
                    .or_else(|| Frame::new(p, t, last.y(), &tol).ok())?
            } else {
                Frame::from_axis(p, t, &tol).ok()?
            };
            previous = Some(f);
            sections.push((u, f));
        }
        if range.periodic {
            // Match the transported angular reference on both sides of a seam.
            let x = sections.first()?.1.x();
            let last = sections.last()?.1;
            let angle = last.y().dot(x).atan2(last.x().dot(x));
            for (u, f) in &mut sections {
                let (sin, cos) = (angle * (*u - range.lo) / (range.hi - range.lo)).sin_cos();
                *f = Frame::new(f.origin(), f.z(), f.x() * cos + f.y() * sin, &tol).ok()?;
            }
        }
        let mut sense = if negative(c) { -1. } else { 1. };
        if let Some(ss) = sides {
            for (_, f) in &sections {
                if let (Some((n, _)), Some((m, _))) = (
                    contact(&ss[0], f.origin(), radius),
                    contact(&ss[1], f.origin(), radius),
                ) {
                    let sine = f.z().dot(n.cross(m));
                    if sine.abs() > tol.angular() {
                        sense *= sine.signum();
                        break;
                    }
                }
            }
        }
        Some(Self {
            radius,
            sense,
            range,
            spine,
            sections,
        })
    }

    /// Angular origin for a chart referenced to a fixed model-space
    /// direction projected onto each normal section of the spine.
    pub fn section_angle(&self, parameter: f64, axis: Vec3) -> Option<f64> {
        let f = self.frame(parameter)?;
        let (x, y) = (axis.dot(f.x()), axis.dot(f.y()));
        (x.hypot(y) > Precision::DEFAULT.angular()).then(|| y.atan2(x) * self.sense)
    }

    fn frame(&self, parameter: f64) -> Option<Frame> {
        let u = self.range.normalize(parameter);
        let i = self
            .sections
            .partition_point(|(t, _)| *t < u)
            .clamp(1, self.sections.len() - 1);
        let (lo, a) = self.sections[i - 1];
        let (hi, b) = self.sections[i];
        let h = hi - lo;
        let t = (u - lo) / h;
        let (center, tangent) = if let Some(c) = &self.spine {
            let d = c.eval(u);
            (d.point, d.d1.normalized(Precision::DEFAULT.solver())?)
        } else {
            let delta = b.origin() - a.origin();
            // Cubic Hermite interpolation of transmitted intersection points.
            let d = a.z() * h;
            let e = b.z() * h;
            let v = delta * 3. - d * 2. - e;
            let w = d + e - delta * 2.;
            (
                a.origin() + (d + (v + w * t) * t) * t,
                (d + (v * 2. + w * (3. * t)) * t).normalized(Precision::DEFAULT.solver())?,
            )
        };
        Frame::new(
            center,
            tangent,
            a.x() * (1. - t) + b.x() * t,
            &Precision::DEFAULT,
        )
        .ok()
    }

    fn eval(&self, uv: Point2) -> Option<Point3> {
        let f = self.frame(uv.x)?;
        let (s, c) = (uv.y * self.sense).sin_cos();
        Some(f.origin() + (f.x() * c + f.y() * s) * self.radius)
    }

    fn project(&self, p: Point3) -> Option<Point2> {
        let mut best = None;
        let mut distance = f64::INFINITY;
        let mut visit = |t: f64, f: Frame| {
            let q = f.to_local(p);
            let err = q.z.hypot(q.x.hypot(q.y) - self.radius);
            if err < distance {
                distance = err;
                best = Some(Point2::new(t, q.y.atan2(q.x) * self.sense));
            }
        };
        // A point of the tube lies on a circle normal to the spine. There
        // can be several stationary parameters: select by radial residual.
        let height = |f: Frame| (p - f.origin()).dot(f.z());
        for pair in self.sections.windows(2) {
            let (mut lo, a) = pair[0];
            let (mut hi, b) = pair[1];
            let (x, y) = (height(a), height(b));
            if x.abs() <= Precision::DEFAULT.solver() {
                visit(lo, a);
            }
            if x.is_sign_positive() == y.is_sign_positive() {
                continue;
            }
            for _ in 0..40 {
                let t = lo.midpoint(hi);
                let f = self.frame(t)?;
                let z = height(f);
                if z.abs() <= Precision::DEFAULT.solver() {
                    visit(t, f);
                    break;
                }
                if x.is_sign_positive() == z.is_sign_positive() {
                    lo = t;
                } else {
                    hi = t;
                }
            }
        }
        if !self.range.periodic {
            let (t, f) = *self.sections.first()?;
            if height(f) <= Precision::DEFAULT.solver() {
                visit(t, f);
            }
            let (t, f) = *self.sections.last()?;
            if height(f) >= -Precision::DEFAULT.solver() {
                visit(t, f);
            }
        }
        best
    }
}

/// Subdivide the chart of a rolling contact without replacing any source
/// sample. Intersection spines use chord length, so one radius bounds the
/// spacing in the narrow end of a taper. The interpolated frame only seeds
/// the two signed offset constraints; the new samples lie on the support.
pub(super) fn contact_path(
    nodes: &Nodes<'_>,
    blend: &RawNode,
    side: usize,
    samples: &[Point3],
) -> Option<Vec<Point3>> {
    let tube = Blend::read(nodes, blend, 2)?;
    let sides = supports(nodes, blend, 2)?;
    tube.contact_stations(&sides, side, samples)
}

impl Blend {
    fn contact_stations(
        &self,
        sides: &[Support; 2],
        side: usize,
        samples: &[Point3],
    ) -> Option<Vec<Point3>> {
        if self.range.periodic || self.spine.is_some() {
            return None;
        }
        let surface = &sides.get(side)?.surface;
        let r = self.radius;
        let (&start, rest) = samples.split_first()?;
        let mut out = vec![start];
        let mut u0 = self.project(start)?.x;
        for &point in rest {
            let u1 = self.project(point)?.x;
            let steps = ((u1 - u0).abs() / r).ceil() as usize;
            if out.len().saturating_add(steps.max(1)) > 4096 {
                return None;
            }
            for j in 1..steps {
                let u = u0 + (u1 - u0) * j as f64 / steps as f64;
                let seed = self.frame(u)?.origin();
                let (center, _) = refine_center(sides, r, seed, r)?;
                let q = surface.eval(surface.project(center)?)?;
                if (q.distance(center) - r).abs() > Precision::DEFAULT.linear() {
                    return None;
                }
                out.push(q);
            }
            out.push(point);
            u0 = u1;
        }
        Some(out)
    }
}

pub(super) fn decode(nodes: &Nodes<'_>, surface: &RawNode) -> SurfaceHint {
    read(nodes, surface).unwrap_or(SurfaceHint::Unknown(surface.node_type))
}

fn read(nodes: &Nodes<'_>, surface: &RawNode) -> Option<SurfaceHint> {
    let radius = || scalar(surface, "radius").filter(|r| *r > Precision::DEFAULT.linear());
    let axis = || frame(surface, "origin", "axis");
    let center = || frame(surface, "center", "axis");
    Some(match surface.node_type {
        50 => SurfaceHint::Plane(frame(surface, "origin", "normal")?),
        51 => SurfaceHint::Cylinder(axis()?, radius()?),
        52 => {
            let s = scalar(surface, "sin_half_angle")?;
            let c = scalar(surface, "cos_half_angle")?;
            if c.abs() <= Precision::DEFAULT.angular() {
                return None;
            }
            SurfaceHint::Cone(axis()?, scalar(surface, "radius")?, s / c)
        }
        53 => SurfaceHint::Sphere(center()?, radius()?),
        54 => SurfaceHint::Torus(
            center()?,
            scalar(surface, "major_radius")?,
            scalar(surface, "minor_radius").filter(|r| *r > Precision::DEFAULT.linear())?,
        ),
        56 => SurfaceHint::Blend(Box::new(Blend::read(nodes, surface, 2)?)),
        60 => {
            let basis = link(nodes, surface, "basis_surface")?;
            // A second offset could be singular and would require reorienting
            // the first offset. Refuse cycles and nested offsets here.
            if matches!(basis.node_type, 56 | 60) {
                return None;
            }
            let delta = scalar(surface, "offset")?;
            SurfaceHint::Offset(
                Box::new(read(nodes, basis)?),
                if negative(basis) { -delta } else { delta },
            )
        }
        67 | 68 | 124 => SurfaceHint::Parametric(Box::new(Parametric::read(nodes, surface)?)),
        _ => return None,
    })
}

impl SurfaceHint {
    /// Original XT node type, even for unsupported geometry.
    pub fn kind(&self) -> u16 {
        match self {
            Self::Plane(_) => 50,
            Self::Cylinder(..) => 51,
            Self::Cone(..) => 52,
            Self::Sphere(..) => 53,
            Self::Torus(..) => 54,
            Self::Blend(_) => 56,
            Self::Offset(..) => 60,
            Self::Parametric(s) => s.kind,
            Self::Unknown(kind) => *kind,
        }
    }

    /// Wrap intervals along the two parameter axes.
    pub fn periods(&self) -> [Option<f64>; 2] {
        match self {
            Self::Cylinder(..) | Self::Cone(..) | Self::Sphere(..) => [Some(TAU), None],
            Self::Torus(..) => [Some(TAU); 2],
            Self::Blend(b) => [b.range.period(), Some(TAU)],
            Self::Offset(s, _) => s.periods(),
            Self::Parametric(s) => s.ranges.map(|r| r.period()),
            _ => [None; 2],
        }
    }

    /// Project a point to the untrimmed carrier for display.
    pub fn project(&self, p: Point3) -> Option<Point2> {
        if !p.is_finite() {
            return None;
        }
        let f = match self {
            Self::Plane(f)
            | Self::Cylinder(f, _)
            | Self::Cone(f, ..)
            | Self::Sphere(f, _)
            | Self::Torus(f, ..) => f,
            Self::Offset(s, _) => return s.project(p),
            Self::Parametric(s) => return s.project(p),
            Self::Blend(b) => return b.project(p),
            Self::Unknown(_) => return None,
        };
        let a = f.to_local(p);
        let angle = a.y.atan2(a.x);
        let rho = a.x.hypot(a.y);
        let uv = match self {
            Self::Plane(_) => Point2::new(a.x, a.y),
            Self::Cylinder(..) => Point2::new(angle, a.z),
            Self::Cone(_, r, k) => Point2::new(angle, (a.z + k * (rho - r)) / (1. + k * k)),
            Self::Sphere(..) => Point2::new(angle, a.z.atan2(rho)),
            Self::Torus(_, major, _) => Point2::new(angle, a.z.atan2(rho - major)),
            _ => return None,
        };
        (uv.x.is_finite() && uv.y.is_finite()).then_some(uv)
    }

    /// Reuse a neighbouring boundary parameter before a full inverse search.
    /// No winding is added here: seam unwrapping belongs to the caller.
    pub fn project_near(&self, p: Point3, prev: Point2) -> Option<Point2> {
        if p.is_finite()
            && prev.x.is_finite()
            && prev.y.is_finite()
            && let Self::Parametric(s) = self
            && let Some((uv, distance)) = s.refine(p, prev)
        {
            if distance <= Precision::DEFAULT.linear() {
                return Some(uv);
            }
            let other = s
                .project(p)
                .and_then(|q| Some((q, p.distance(s.eval(q)?.point))));
            return Some(match other {
                Some((q, d)) if d < distance => q,
                _ => uv,
            });
        }
        self.project(p)
    }

    /// Evaluate a surface point in model coordinates.
    pub fn eval(&self, uv: Point2) -> Option<Point3> {
        if !uv.x.is_finite() || !uv.y.is_finite() {
            return None;
        }
        let (s, c) = uv.x.sin_cos();
        let v = uv.y;
        let radial = |f: &Frame, r, z| f.to_world(Vec3::new(r * c, r * s, z));
        let point = match self {
            Self::Plane(f) => f.to_world(Vec3::new(uv.x, v, 0.)),
            Self::Cylinder(f, r) => radial(f, *r, v),
            Self::Cone(f, r, k) => radial(f, r + k * v, v),
            Self::Sphere(f, r) => radial(f, r * v.cos(), r * v.sin()),
            Self::Torus(f, major, minor) => radial(f, major + minor * v.cos(), minor * v.sin()),
            Self::Parametric(s) => s.eval(uv)?.point,
            Self::Blend(b) => b.eval(uv)?,
            Self::Offset(basis, delta) => {
                let (p, n) = basis.point_normal(uv)?;
                p + n * *delta
            }
            Self::Unknown(_) => return None,
        };
        point.is_finite().then_some(point)
    }

    fn point_normal(&self, uv: Point2) -> Option<(Point3, Vec3)> {
        let (s, c) = uv.x.sin_cos();
        let radial = |f: &Frame| f.x() * c + f.y() * s;
        let n = match self {
            Self::Plane(f) => f.z(),
            Self::Cylinder(f, _) => radial(f),
            Self::Cone(f, _, slope) => {
                (radial(f) - f.z() * *slope).normalized(Precision::DEFAULT.solver())?
            }
            Self::Sphere(f, _) | Self::Torus(f, ..) => radial(f) * uv.y.cos() + f.z() * uv.y.sin(),
            Self::Parametric(s) => {
                let d = s.eval(uv)?;
                return Some((d.point, d.normal(&Precision::DEFAULT)?));
            }
            _ => return None,
        };
        Some((self.eval(uv)?, n))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_core::{Error, Result};
    use gensolid_geom::BSurface;
    use proptest::prelude::*;

    fn check_inverse(s: &SurfaceHint, uv: Point2) -> bool {
        let Some(q) = s.eval(uv) else {
            return false;
        };
        let near = Point2::new(uv.x + 0.1, uv.y - 0.1);
        [s.project(q), s.project_near(q, near)]
            .into_iter()
            .all(|t| {
                t.and_then(|t| s.eval(t))
                    .is_some_and(|p| p.distance(q) <= Precision::DEFAULT.linear())
            })
    }

    proptest! {
        #[test]
        fn analytic_inverses_in_rotated_frames(
            angle in -TAU..TAU, u in -TAU..TAU, v in -0.5_f64..0.5,
            r in 0.01_f64..4., slope in -0.9_f64..0.9
        ) {
            let axis=Vec3::new(angle.cos(),angle.sin(),1.);
            let Ok(f)=Frame::from_axis(Point3::new(1.,-3.,2.),axis,&Precision::DEFAULT) else {
                return Err(TestCaseError::fail("invalid rotated frame"));
            };
            let uv=Point2::new(u,v);
            for s in [
                SurfaceHint::Plane(f),
                SurfaceHint::Cylinder(f,r),
                SurfaceHint::Cone(f,1.+r,slope),
                SurfaceHint::Sphere(f,r),
                SurfaceHint::Torus(f,2.*r,r),
                SurfaceHint::Torus(f,-0.5*r,r),
                SurfaceHint::Offset(Box::new(SurfaceHint::Cylinder(f,r)),r),
            ] {
                prop_assert!(check_inverse(&s,uv),"{s:?}");
            }
        }
    }

    #[test]
    fn projects_unbounded_spin_sweep_and_rational_patch() -> Result<()> {
        let p = &Precision::DEFAULT;
        let mut store = GeomStore::new();
        let line = store.add_curve(Curve::Line(Line::new(
            Point3::new(1., 0., 0.),
            Vec3::new(0., 1., 1.),
            p,
        )?))?;
        let circle = store.add_curve(Curve::Circle(Circle::new(Frame::WORLD, 2., p)?))?;
        let knots = vec![0., 0., 1., 1.];
        let patch = BSurface::new(
            1,
            1,
            knots.clone(),
            knots,
            2,
            2,
            vec![
                Point3::ORIGIN,
                Point3::from_vec(Vec3::Y),
                Point3::from_vec(Vec3::X),
                Point3::new(1., 1., 1.),
            ],
            Some(vec![1., 2., 3., 1.]),
        )?;
        for (geom, kind) in [
            (Surface::Swept(Swept::new(circle, Vec3::Z, p)?), 67),
            (
                Surface::Spun(Spun::new(line, Point3::ORIGIN, Vec3::Z, p)?),
                68,
            ),
            (Surface::BSurface(patch), 124),
        ] {
            let parametric = Parametric::new(store.clone(), geom, kind, [false; 2])
                .ok_or_else(|| Error::internal("invalid test carrier"))?;
            let s = SurfaceHint::Parametric(Box::new(parametric));
            assert_eq!(s.kind(), kind);
            for uv in [
                Point2::new(0., 0.),
                Point2::new(0.35, 0.77),
                Point2::new(1., 1.),
            ] {
                assert!(check_inverse(&s, uv), "{s:?} at {uv:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn circular_sections_follow_a_straight_spine() -> Result<()> {
        let end = Frame::new(
            Point3::from_vec(Vec3::Z),
            Vec3::Z,
            Vec3::X,
            &Precision::DEFAULT,
        )?;
        let s = SurfaceHint::Blend(Box::new(Blend {
            radius: 0.5,
            sense: -1.,
            range: ParamRange::bounded(0., 1.),
            spine: None,
            sections: vec![(0., Frame::WORLD), (1., end)],
        }));
        assert_eq!(s.periods(), [None, Some(TAU)]);
        assert!(check_inverse(&s, Point2::new(0.25, TAU + 0.5)));
        assert_eq!(
            s.eval(Point2::new(0.5, 0.)),
            Some(Point3::new(0.5, 0., 0.5))
        );
        Ok(())
    }

    #[test]
    fn rolling_contact_refines_both_sides_and_keeps_chart_samples() -> Result<()> {
        let p = &Precision::DEFAULT;
        let radius = 0.25;
        let side = |n| -> Result<Support> {
            Ok(Support {
                surface: SurfaceHint::Plane(Frame::new(Point3::ORIGIN, n, Vec3::Z, p)?),
                offset: radius,
            })
        };
        let sides = [side(Vec3::X)?, side(Vec3::Y)?];
        // A deliberately biased spine tests the two offset equations, not
        // just subdivision or projection onto one of the two walls.
        let seed = |z| Frame::new(Point3::new(0.22, 0.3, z), Vec3::Z, Vec3::X, p);
        let tube = Blend {
            radius,
            sense: 1.,
            range: ParamRange::bounded(0., 1.),
            spine: None,
            sections: vec![(0., seed(0.)?), (1., seed(1.)?)],
        };
        for (i, axis) in [Vec3::Y, Vec3::X].into_iter().enumerate() {
            let position = |z| Point3::from_vec(axis * radius + Vec3::Z * z);
            let input = [position(1.), position(0.625), position(0.)];
            let path = tube
                .contact_stations(&sides, i, &input)
                .ok_or_else(|| Error::internal("no rolling contact"))?;
            assert_eq!(path.first(), input.first());
            assert_eq!(path.last(), input.last());
            assert!(path.contains(&input[1]));
            for &point in &path {
                assert!(point.distance(position(point.z)) <= p.solver());
            }
            for pair in path.windows(2) {
                assert!(pair[0].z > pair[1].z);
                assert!(pair[0].distance(pair[1]) <= radius + p.solver());
            }
        }
        Ok(())
    }

    #[test]
    fn invalid_coordinates_and_unknowns_are_not_drawable() {
        let unknown = SurfaceHint::Unknown(809);
        assert_eq!(unknown.kind(), 809);
        assert!(unknown.project(Point3::ORIGIN).is_none());
        assert!(unknown.eval(Point2::new(0., 0.)).is_none());
        let plane = SurfaceHint::Plane(Frame::WORLD);
        assert!(plane.eval(Point2::new(f64::INFINITY, 0.)).is_none());
        assert!(plane.project(Point3::new(0., f64::NAN, 0.)).is_none());
    }
}
