//! Refine the interiors of trimmed charts. Bisect both uses of a selected
//! diagonal together. Never create a T-junction along an XT edge.
use super::{Boundary, Sample, Tri, chart::Patch, edge, sides};
use gensolid_math::{Interval, Point2, Point3, Sign};
use std::collections::{HashMap, HashSet};

fn split(t: Tri, mids: [Option<usize>; 3], out: &mut Vec<Tri>) {
    let [a, b, c] = t;
    let [ab, bc, ca] = mids;
    match (ab, bc, ca) {
        (None, None, None) => out.push(t),
        (Some(d), Some(e), Some(f)) => out.extend([[a, d, f], [d, b, e], [e, c, f], [d, e, f]]),
        (Some(d), None, None) => out.extend([[a, d, c], [d, b, c]]),
        (Some(d), Some(e), None) => out.extend([[d, b, e], [a, d, e], [a, e, c]]),
        _ => split([b, c, a], [bc, ca, ab], out),
    }
}

/// Worst normal agreement on an interior edge. This ranks display
/// candidates only. Incidence and trim orientation are checked separately.
pub(super) fn quality(patch: &Patch, points: &[Point3]) -> Option<f64> {
    let mut worst = 1_f64;
    let mut normals = HashMap::new();
    for &tri in &patch.tris {
        let t = tri.map(|i| patch.samples[i].id);
        let [a, b, c] = t.map(|i| points[i]);
        let n = (b - a)
            .cross(c - a)
            .normalized(gensolid_core::Precision::DEFAULT.solver().powi(2))?;
        for (i, j) in sides(t) {
            if let Some(m) = normals.remove(&edge(i, j)) {
                worst = worst.min(n.dot(m));
            } else {
                normals.insert(edge(i, j), n);
            }
        }
    }
    Some(worst)
}

impl Patch {
    /// A curved face cut by a plane can have a non-convex trim in UV.
    /// Three samples on that trim make an artificial triangle on the cap.
    /// Put a surface point just inside the trim to support its chords.
    pub(super) fn support_trims(
        &mut self,
        points: &mut Vec<Point3>,
        face: &super::FaceBoundary,
        planes: &HashMap<(usize, usize), super::Frame>,
    ) {
        let saved = points.len();
        let mut extra = Vec::new();
        let linear = gensolid_core::Precision::DEFAULT.linear();
        let [sx, sy] = self.scale;
        let mut budget = 2_000_000usize;
        for &tri in &self.tris {
            for (i, j) in sides(tri) {
                let (a, b) = (self.samples[i], self.samples[j]);
                let Some(frame) = planes.get(&edge(a.id, b.id)) else {
                    continue;
                };
                if !tri
                    .iter()
                    .all(|&k| frame.to_local(points[self.samples[k].id]).z.abs() <= linear)
                {
                    continue;
                }
                let dx = (b.p.x - a.p.x) * sx;
                let dy = (b.p.y - a.p.y) * sy;
                let p = Point2::new(
                    a.p.x.midpoint(b.p.x) - dy * 0.5 / sx,
                    a.p.y.midpoint(b.p.y) + dx * 0.5 / sy,
                );
                if budget < self.tris.len() || points.len() >= 2_000_000 {
                    break;
                }
                budget -= self.tris.len();
                if self.contains(p)
                    && let Some(q) = face.surface.eval(p)
                    && frame.to_local(q).z.abs() > linear
                {
                    extra.push(Sample {
                        id: points.len(),
                        p,
                    });
                    points.push(q);
                }
            }
        }
        self.insert_samples(points, face, saved, extra);
    }

    fn contains(&self, p: Point2) -> bool {
        self.tris.iter().any(|&t| {
            sides(t).into_iter().all(|(a, b)| {
                super::orient2d(self.samples[a].p, self.samples[b].p, p) == Some(Sign::Positive)
            })
        })
    }

    /// A densely sampled, nearly straight trim can generate a fan of tiny
    /// triangles with a distant third vertex. Give it a nearby interior
    /// vertex on the original plane. Never replace or move trim samples.
    pub(super) fn stabilize_plane(&mut self, points: &mut Vec<Point3>, face: &super::FaceBoundary) {
        let linear = gensolid_core::Precision::DEFAULT.linear();
        let mut extra: Vec<Sample> = Vec::new();
        let saved = points.len();
        let mut budget = 2_000_000usize;
        for &tri in &self.tris {
            let q = tri.map(|i| self.samples[i].p);
            let length = |a: usize, b: usize| (q[a].x - q[b].x).hypot(q[a].y - q[b].y);
            let mut lengths = [
                (length(0, 1), 0, 1),
                (length(1, 2), 1, 2),
                (length(2, 0), 2, 0),
            ];
            lengths.sort_by(|a, b| a.0.total_cmp(&b.0));
            let [(short, i, j), _, (long, _, _)] = lengths;
            let dx = q[j].x - q[i].x;
            let dy = q[j].y - q[i].y;
            let k = 3 - i - j;
            let area = (dx * (q[k].y - q[i].y) - dy * (q[k].x - q[i].x)).abs();
            if area > linear * long || short <= linear || points.len() >= 2_000_000 {
                continue;
            }
            let radius = (short * long).sqrt();
            let p = Point2::new(
                q[i].x.midpoint(q[j].x) - dy * radius / short,
                q[i].y.midpoint(q[j].y) + dx * radius / short,
            );
            if extra
                .iter()
                .any(|s| (s.p.x - p.x).hypot(s.p.y - p.y) <= radius)
            {
                continue;
            }
            if budget < self.tris.len() {
                break;
            }
            budget -= self.tris.len();
            if self.contains(p)
                && let Some(pt) = face.surface.eval(p)
            {
                extra.push(Sample {
                    id: points.len(),
                    p,
                });
                points.push(pt);
            }
        }
        self.insert_samples(points, face, saved, extra);
    }

    fn insert_samples(
        &mut self,
        points: &mut Vec<Point3>,
        face: &super::FaceBoundary,
        saved: usize,
        extra: Vec<Sample>,
    ) {
        if extra.is_empty() {
            return;
        }
        let mut trial = self.clone();
        trial.samples.extend(extra);
        if trial.rebuild().is_some()
            && trial.matches_trims(points, &face.loops)
            // A planar patch is already final. Curved patches are ranked
            // only after their remaining long diagonals are subdivided.
            && (face.surface.kind()!=50 || quality(&trial, points).is_some_and(f64::is_sign_positive))
        {
            *self = trial;
        } else {
            points.truncate(saved);
        }
    }

    pub(super) fn refine(
        &mut self,
        points: &mut Vec<Point3>,
        loops: &Boundary,
        chord: f64,
        eval: impl Fn(Point2) -> Option<Point3>,
    ) -> Option<()> {
        let base = points.len();
        let seed = self.clone();
        self.subdivide(points, loops, chord, &eval, Strategy::Bisect)?;
        let mut best = quality(self, points).unwrap_or(f64::NEG_INFINITY);
        if best.is_sign_positive() {
            return Some(());
        }
        let mut chosen = points.split_off(base);
        // Retriangulate in the original chart first. If the local metric
        // varies strongly, try dyadic changes of aspect ratio. Neither
        // operation changes the source trims, seam pairing or chord goal.
        let scales = std::iter::once(1.).chain((1..=4).flat_map(|level| {
            let scale = 2_f64.powi(level);
            [scale, scale.recip()]
        }));
        for (factor, strategy) in std::iter::once((1., Strategy::Delaunay))
            .chain(scales.clone().map(|s| (s, Strategy::Protected)))
            .chain(scales.map(|s| (s, Strategy::Clear)))
        {
            let mut trial = seed.clone();
            trial.scale[0] *= factor;
            if trial.rebuild().is_some()
                && trial
                    .subdivide(points, loops, chord, &eval, strategy)
                    .is_some()
                && let Some(score) = quality(&trial, points)
                && score.total_cmp(&best).is_gt()
                && trial.matches_trims(points, loops)
            {
                best = score;
                chosen = points.split_off(base);
                *self = trial;
                if best.is_sign_positive() {
                    break;
                }
            }
            points.truncate(base);
        }
        points.extend(chosen);
        Some(())
    }

    fn matches_trims(&self, points: &[Point3], loops: &Boundary) -> bool {
        let mut tris = self.global();
        super::orient(&mut tris, loops) && super::inspect(points, &tris).is_ok()
    }

    fn subdivide(
        &mut self,
        points: &mut Vec<Point3>,
        loops: &Boundary,
        chord: f64,
        eval: &impl Fn(Point2) -> Option<Point3>,
        strategy: Strategy,
    ) -> Option<()> {
        let mut locked = HashSet::new();
        for ring in loops {
            for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                locked.insert(edge(a, b));
            }
        }
        // The count limits are for display memory, not geometric tolerances.
        let limit = (self.tris.len() * 16).clamp(2048, 300_000);
        // Bound the extra work of checking samples against nearby chords.
        let mut budget = 8_000_000usize;
        for _ in 0..7 {
            let mut local = HashMap::new();
            let mut global = HashMap::new();
            let mut next = Vec::new();
            for &tri in &self.tris {
                let mut mids = [None; 3];
                for (k, (a, b)) in sides(tri).into_iter().enumerate() {
                    let idx = edge(a, b);
                    let s = self.samples[a];
                    let t = self.samples[b];
                    let key = edge(s.id, t.id);
                    if locked.contains(&key) {
                        continue;
                    }
                    if let Some(&value) = local.get(&idx) {
                        mids[k] = value;
                        continue;
                    }
                    let p = Point2::new((s.p.x + t.p.x) * 0.5, (s.p.y + t.p.y) * 0.5);
                    let u = points[s.id];
                    let v = points[t.id];
                    let chord_mid = u + (v - u) * 0.5;
                    let mid = eval(p)?;
                    if mid.distance(chord_mid) > chord {
                        if !mid.is_finite() || points.len() >= 2_000_000 {
                            return None;
                        }
                        if matches!(strategy, Strategy::Protected | Strategy::Clear) {
                            budget = budget.checked_sub(self.constraints.len())?;
                            if self.constraints.iter().any(|&[i, j]| {
                                let (a, b) = (self.samples[i], self.samples[j]);
                                locked.contains(&edge(a.id, b.id))
                                    && encroaches(
                                        [a, b],
                                        self.scale,
                                        p,
                                        mid,
                                        points,
                                        eval,
                                        strategy,
                                    )
                            }) {
                                local.insert(idx, None);
                                continue;
                            }
                        }
                        let id = *global.entry(key).or_insert_with(|| {
                            points.push(mid);
                            points.len() - 1
                        });
                        mids[k] = Some(self.samples.len());
                        self.samples.push(Sample { id, p });
                    }
                    local.insert(idx, mids[k]);
                }
                split(tri, mids, &mut next);
            }
            if next.len() == self.tris.len() {
                break;
            }
            self.tris = next;
            if !matches!(strategy, Strategy::Bisect) {
                // Both copies of a bisected seam are constraints in UV, but
                // their new vertices still share one index in model space.
                let mut extra = Vec::new();
                for [a, b] in &mut self.constraints {
                    if let Some(Some(i)) = local.get(&edge(*a, *b)) {
                        extra.push([*i, *b]);
                        *b = *i;
                    }
                }
                self.constraints.extend(extra);
                self.rebuild()?;
            }
            if self.tris.len() >= limit {
                break;
            }
        }
        Some(())
    }
}

#[derive(Clone, Copy)]
enum Strategy {
    Bisect,
    Delaunay,
    Protected,
    // Keep the entire diametral disk clear for a highly curved trim
    // where a linear parameter fraction does not locate the closest point.
    Clear,
}

/// A shared 3D trim is a chord of the surface. A new point inside its
/// diametral disk can fall *behind* that chord, even though its UV position
/// is inside the face. Avoid placing it in the gap between curve and chord.
fn encroaches(
    [a, b]: [Sample; 2],
    [sx, sy]: [f64; 2],
    p: Point2,
    mid: Point3,
    points: &[Point3],
    eval: &impl Fn(Point2) -> Option<Point3>,
    strategy: Strategy,
) -> bool {
    let x = (b.p.x - a.p.x) * sx;
    let y = (b.p.y - a.p.y) * sy;
    let u = (p.x - a.p.x) * sx;
    let v = (p.y - a.p.y) * sy;
    let dot =
        Interval::point(u) * Interval::point(u - x) + Interval::point(v) * Interval::point(v - y);
    if dot.sign() != Some(Sign::Negative) {
        return false;
    }
    if matches!(strategy, Strategy::Clear) {
        return true;
    }
    let t = (u * x + v * y) / (x * x + y * y);
    let q = points[a.id] + (points[b.id] - points[a.id]) * t;
    let uv = Point2::new(a.p.x + t * (b.p.x - a.p.x), a.p.y + t * (b.p.y - a.p.y));
    eval(uv).is_some_and(|curve| mid.distance(curve) <= q.distance(curve))
}

/// Two faces can choose the same pair of boundary vertices as a diagonal.
/// Such diagonals are not source edges. Give each additional use its own
/// surface sample so that it cannot accidentally weld unrelated interiors.
pub(super) fn separate(
    tris: Vec<Tri>,
    points: &mut Vec<Point3>,
    face: &super::FaceBoundary,
    occupied: &mut HashSet<(usize, usize)>,
    boundary_count: usize,
    chord: f64,
) -> Vec<Tri> {
    let mut mids = HashMap::new();
    let mut local = HashSet::new();
    for ids in &face.loops {
        for (&i, &j) in ids.iter().zip(ids.iter().cycle().skip(1)) {
            local.insert(edge(i, j));
        }
    }
    for &t in &tris {
        for (a, b) in sides(t) {
            let key = edge(a, b);
            if key.1 >= boundary_count || !local.insert(key) || occupied.insert(key) {
                continue;
            }
            let mid = points[a] + (points[b] - points[a]) * 0.5;
            let sample = face
                .surface
                .project(mid)
                .and_then(|p| face.surface.eval(p))
                .filter(|p| p.distance(mid) <= chord)
                .unwrap_or(mid);
            mids.insert(key, points.len());
            points.push(sample);
        }
    }
    if mids.is_empty() {
        return tris;
    }
    let mut result = Vec::with_capacity(tris.len() + 2 * mids.len());
    for t in tris {
        split(
            t,
            sides(t).map(|(i, j)| mids.get(&edge(i, j)).copied()),
            &mut result,
        );
    }
    result
}
