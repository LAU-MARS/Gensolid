//! Cut periodic carriers at a trim vertex. Duplicate chart coordinates at
//! the cut retain a single shared index in the output mesh.
use super::{
    FaceBoundary, Sample,
    chart::{Patch, bounds, orient},
};
use gensolid_math::{Point2, Point3, Sign, orient2d};

type Periods = [Option<f64>; 2];

fn nearest(p: Point2, reference: Point2, periods: Periods) -> Point2 {
    let wrap = |x: f64, target: f64, period: Option<f64>| {
        period.map_or(x, |d| x + ((target - x) / d).round() * d)
    };
    Point2::new(
        wrap(p.x, reference.x, periods[0]),
        wrap(p.y, reference.y, periods[1]),
    )
}

fn center(loop_: &[Sample]) -> Point2 {
    let (lo, hi) = bounds(loop_);
    Point2::new((lo.x + hi.x) * 0.5, (lo.y + hi.y) * 0.5)
}
fn align(loop_: &mut [Sample], reference: Point2, periods: Periods) {
    let old = center(loop_);
    let new = nearest(old, reference, periods);
    for s in loop_ {
        s.p.x += new.x - old.x;
        s.p.y += new.y - old.y;
    }
}
fn unwrap_ring(ring: &mut [Sample], periods: Periods) -> [i32; 2] {
    let mut prev = ring[0].p;
    for s in ring.iter_mut().skip(1) {
        s.p = nearest(s.p, prev, periods);
        prev = s.p;
    }
    let p = ring[0].p;
    let end = nearest(p, prev, periods);
    let count = |d: f64, period: Option<f64>| period.map_or(0, |t| (d / t).round() as i32);
    [
        count(end.x - p.x, periods[0]),
        count(end.y - p.y, periods[1]),
    ]
}
fn setup(mut rings: Vec<Vec<Sample>>, normalized: bool, face: &FaceBoundary) -> Option<Patch> {
    let periods = face.surface.periods();
    let (outer, _) = rings.iter().enumerate().max_by(|(_, a), (_, b)| {
        let extent = |ring: &[Sample]| {
            let (lo, hi) = bounds(ring);
            (hi.x - lo.x) * (hi.y - lo.y)
        };
        extent(a).total_cmp(&extent(b))
    })?;
    let reference = center(&rings[outer]);
    for ring in &mut rings {
        align(ring, reference, periods);
    }
    let (lo, hi) = bounds(&rings[outer]);
    let (du, dv) = (hi.x - lo.x, hi.y - lo.y);
    // Angular and linear coordinates have different units. Measure the
    // local metric on the carrier to avoid tracing diagonals across turns
    // of a narrow helix in its normalized parameter rectangle.
    let metric = || {
        let q = face.surface.eval(reference)?;
        let x = face
            .surface
            .eval(Point2::new(reference.x + du / 512., reference.y))?;
        let y = face
            .surface
            .eval(Point2::new(reference.x, reference.y + dv / 512.))?;
        let scale = [q.distance(x) / du, q.distance(y) / dv];
        scale
            .iter()
            .all(|r| r.is_finite() && *r > gensolid_core::Precision::DEFAULT.solver())
            .then_some(scale)
    };
    let unit = [1.; 2];
    let scales = if normalized {
        [metric().unwrap_or(unit), [du.recip(), dv.recip()]]
    } else {
        [unit, unit]
    };
    for scale in scales.into_iter().take(if normalized { 2 } else { 1 }) {
        if let Some(patch) = Patch::triangulate(&rings, scale)
            && orient(&mut patch.global(), &face.loops)
        {
            return Some(patch);
        }
    }
    None
}

/// Connect two oppositely winding loops along one shared cut. Test distinct
/// cut locations when the first one intersects a drilled hole.
fn annulus(
    a: Vec<Sample>,
    b: Vec<Sample>,
    holes: Vec<Vec<Sample>>,
    face: &FaceBoundary,
    points: &[Point3],
) -> Option<Patch> {
    let periods = face.surface.periods();
    let n = a.len();
    let trials = n.min(80);
    // For helical trims the cut must open at an exposed end of the
    // thread. An arbitrary angular seam can cross many turns.
    let height = |s: &Sample| if periods[0].is_some() { s.p.y } else { s.p.x };
    let target = if periods[0].is_some() {
        center(&b).y
    } else {
        center(&b).x
    };
    let closest = (0..n).min_by(|&i, &j| {
        (height(&a[i]) - target)
            .abs()
            .total_cmp(&(height(&a[j]) - target).abs())
    })?;
    for step in 0..=trials {
        let i = if step == 0 {
            closest
        } else {
            (step - 1) * n / trials
        };
        let p = points[a[i].id];
        let j = b
            .iter()
            .enumerate()
            .min_by(|(_, left), (_, right)| {
                p.distance(points[left.id])
                    .total_cmp(&p.distance(points[right.id]))
            })?
            .0;
        let mut path = Vec::with_capacity(a.len() + b.len() + 2);
        for (ring, index) in [(&a, i), (&b, j)] {
            path.extend(
                ring.iter()
                    .cycle()
                    .skip(index)
                    .take(ring.len() + 1)
                    .copied(),
            );
        }
        unwrap_ring(&mut path, periods);
        // Both axes of a torus wrap. A bend may sweep more than half a
        // revolution, so the closest copy can describe its complement.
        if face.surface.kind() == 54
            && let [Some(u), Some(v)] = periods
        {
            let p = path[0].p;
            let q = path[a.len()].p;
            let r = path[a.len() + 1].p;
            let sense = orient2d(p, q, r)?;
            let want = if face.reversed {
                Sign::Negative
            } else {
                Sign::Positive
            };
            if sense != want && sense != Sign::Zero {
                let wu = ((q.x - p.x) / u).round() as i32;
                let wv = ((q.y - p.y) / v).round() as i32;
                let sign = if face.reversed { -1. } else { 1. };
                for t in &mut path[a.len() + 1..] {
                    t.p.x -= sign * wv as f64 * u;
                    t.p.y += sign * wu as f64 * v;
                }
            }
        }
        let mut rings = holes.clone();
        rings.push(path);
        if let Some(patch) = setup(rings, true, face) {
            return Some(patch);
        }
        if holes.is_empty() && step >= 12 {
            break;
        }
    }
    None
}

pub(super) fn project(face: &FaceBoundary, points: &[Point3]) -> Option<Patch> {
    let periods = face.surface.periods();
    let mut loops = Vec::new();
    let mut bands = Vec::new();
    for ids in &face.loops {
        if ids.len() < 3 {
            return None;
        }
        let mut ring = Vec::with_capacity(ids.len());
        let mut previous = None;
        for &id in ids {
            let p = match previous {
                Some(prior) => face.surface.project_near(points[id], prior),
                None => face.surface.project(points[id]),
            }?;
            ring.push(Sample { id, p });
            previous = Some(p);
        }
        let shift = unwrap_ring(&mut ring, periods);
        if shift == [0, 0] {
            loops.push(ring);
        } else {
            bands.push((shift, ring));
        }
    }
    if bands.is_empty() {
        return setup(loops, face.surface.kind() != 50, face);
    }
    if bands.len() == 2 {
        let (x, b) = bands.pop()?;
        let (y, a) = bands.pop()?;
        if x[0].checked_neg() == Some(y[0]) && x[1].checked_neg() == Some(y[1]) {
            return annulus(a.clone(), b.clone(), loops.clone(), face, points)
                .or_else(|| annulus(b, a, loops, face, points));
        }
    }
    None
}

/// Near tangency, chords of two trims can cross in a rotating section
/// frame. Reparameterize the azimuth about a fixed axis projected into
/// each section. Both the boundary and all new samples use the same frame.
pub(super) fn blend_better(
    face: &FaceBoundary,
    points: &mut Vec<Point3>,
    chord: f64,
    mut best: f64,
) -> Option<Vec<super::Tri>> {
    use gensolid_math::Vec3;
    use gensolid_xt::preview::surface::SurfaceHint;
    let SurfaceHint::Blend(blend) = &face.surface else {
        return None;
    };
    let [ids] = face.loops.as_slice() else {
        return None;
    };
    if ids.len() < 3 {
        return None;
    }
    let samples = ids
        .iter()
        .map(|&id| {
            Some(Sample {
                id,
                p: face.surface.project(points[id])?,
            })
        })
        .collect::<Option<Vec<_>>>()?;
    let saved = points.len();
    // An axis nearly tangent to the spine can rotate a section by half
    // a turn in a very short interval. Compare the resulting triangles
    // in 3D instead of accepting the first non-crossing parameter loop.
    let mut selected = None;
    let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z];
    for axis in [x, y, z, x + y, x - y, x + z, x - z, y + z, y - z] {
        let Some(mut ring) = samples
            .iter()
            .map(|&Sample { id, p }| {
                let angle = blend.section_angle(p.x, axis)?;
                Some(Sample {
                    id,
                    p: Point2::new(p.x, p.y - angle),
                })
            })
            .collect::<Option<Vec<_>>>()
        else {
            continue;
        };
        if unwrap_ring(&mut ring, face.surface.periods()) != [0, 0] {
            continue;
        }
        let (lo, hi) = bounds(&ring);
        let scale = [(hi.x - lo.x).recip(), (hi.y - lo.y).recip()];
        let Some(mut patch) = Patch::triangulate(&[ring], scale) else {
            continue;
        };
        let eval = |p: Point2| {
            let angle = blend.section_angle(p.x, axis)?;
            face.surface.eval(Point2::new(p.x, p.y + angle))
        };
        if patch.refine(points, &face.loops, chord, eval).is_some()
            && let Some(score) = super::refine::quality(&patch, points)
            && score.total_cmp(&best).is_gt()
        {
            let mut tris = patch.global();
            if orient(&mut tris, &face.loops) {
                best = score;
                selected = Some((tris, points.split_off(saved)));
            }
        }
        points.truncate(saved);
    }
    let (tris, extra) = selected?;
    points.extend(extra);
    Some(tris)
}
