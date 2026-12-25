//! Parameterizations without an artificial pole along a trim.
use super::{
    FaceBoundary, Sample, Tri,
    chart::{Patch, orient},
};
use gensolid_core::Precision;
use gensolid_math::{Frame, Point2, Point3, Vec3};
use gensolid_xt::preview::surface::SurfaceHint;

pub(super) fn apex(face: &FaceBoundary, points: &mut Vec<Point3>) -> Option<Vec<Tri>> {
    if !matches!(face.surface.kind(), 52 | 68) || face.loops.len() != 2 {
        return None;
    }
    let center = *face.loops.iter().find(|r| r.len() == 1)?.first()?;
    let ring = face.loops.iter().find(|r| r.len() >= 3)?;
    if face.surface.kind() == 68 {
        return spun_disk(face, points, center, ring);
    }
    let strip = ring;
    let mut triangles = Vec::new();
    triangles.extend(
        strip
            .iter()
            .zip(strip.iter().cycle().skip(1))
            .map(|(&a, &b)| [a, b, center]),
    );
    Some(triangles)
}

/// Project the profile parameter and azimuth into a disk. Multiple trim
/// points on the same meridian must not be swept to the tip as parallel
/// strips. The disk chart retains those points as one radial trim.
fn spun_disk(
    face: &FaceBoundary,
    points: &mut Vec<Point3>,
    center: usize,
    ring: &[usize],
) -> Option<Vec<Tri>> {
    let tip = face.surface.project(points[center])?.x;
    let mut rim = Vec::with_capacity(ring.len());
    let mut inner = f64::INFINITY;
    let mut direction = None;
    for &id in ring {
        let uv = face.surface.project(points[id])?;
        let r = uv.x - tip;
        if r.abs() <= Precision::DEFAULT.solver()
            || direction.is_some_and(|d| d != r.is_sign_positive())
        {
            return None;
        }
        direction = Some(r.is_sign_positive());
        let (s, c) = uv.y.sin_cos();
        rim.push(Sample {
            id,
            p: Point2::new(r.abs() * c, r.abs() * s),
        });
    }
    for (a, b) in rim.iter().zip(rim.iter().cycle().skip(1)) {
        let dx = b.p.x - a.p.x;
        let dy = b.p.y - a.p.y;
        let t = (-(a.p.x * dx + a.p.y * dy) / (dx * dx + dy * dy)).clamp(0., 1.);
        inner = inner.min((a.p.x + t * dx).hypot(a.p.y + t * dy));
    }
    let sign = if direction? { 1. } else { -1. };
    let mut interior = vec![Sample {
        id: center,
        p: Point2::new(0., 0.),
    }];
    let layers = 32;
    let count = ring.len().clamp(32, 160);
    if points.len() + layers * count > 2_000_000 {
        return None;
    }
    for j in 1..layers {
        let radius = inner * j as f64 / layers as f64;
        let n = (count * j / layers).max(8);
        for i in 0..n {
            let angle = std::f64::consts::TAU * i as f64 / n as f64;
            let (s, c) = angle.sin_cos();
            let p = Point2::new(radius * c, radius * s);
            interior.push(Sample {
                id: points.len(),
                p,
            });
            points.push(face.surface.eval(Point2::new(tip + sign * radius, angle))?);
        }
    }
    let mut tris = Patch::with_interior(&[rim], [1.; 2], &interior)?.global();
    (tris.iter().any(|t| t.contains(&center)) && orient(&mut tris, &face.loops)).then_some(tris)
}

pub(super) fn sphere(
    face: &FaceBoundary,
    points: &mut Vec<Point3>,
    chord: f64,
) -> Option<Vec<Tri>> {
    let SurfaceHint::Sphere(frame, radius) = face.surface else {
        return None;
    };
    let center = frame.origin();
    let mut area = Vec3::ZERO;
    for ring in &face.loops {
        for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            area += (points[a] - center).cross(points[b] - center);
        }
    }
    // The boundary area vector points to the retained cap, even when the
    // face straddles a latitude pole. Project from the opposite pole.
    let prec = Precision::DEFAULT;
    let axis = area.normalized(prec.solver().powi(2))?;
    let f = Frame::from_axis(center, if face.reversed { -axis } else { axis }, &prec).ok()?;
    let rings = face
        .loops
        .iter()
        .map(|ring| {
            ring.iter()
                .map(|&id| {
                    let local = f.to_local(points[id]);
                    let d = radius + local.z;
                    (d > prec.solver()).then_some(Sample {
                        id,
                        p: Point2::new(local.x / d, local.y / d),
                    })
                })
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    let eval = |p: Point2| {
        let sq = p.x * p.x + p.y * p.y;
        Some(f.to_world(Vec3::new(2. * p.x, 2. * p.y, 1. - sq) * (radius / (1. + sq))))
    };
    let mut interior = Vec::new();
    let mut target = chord;
    // A tiny hole in an otherwise complete sphere maps to a large disk.
    // Seed it uniformly in polar angle: linear subdivision of a diameter
    // in stereographic coordinates under-samples the opposite hemisphere.
    if let [ring] = rings.as_slice()
        && ring.len() >= 3
    {
        let mut min_r = f64::INFINITY;
        for (a, b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let dx = b.p.x - a.p.x;
            let dy = b.p.y - a.p.y;
            let t = (-(a.p.x * dx + a.p.y * dy) / (dx * dx + dy * dy)).clamp(0., 1.);
            min_r = min_r.min((a.p.x + t * dx).hypot(a.p.y + t * dy));
        }
        if min_r > 1.0 && min_r.is_finite() {
            target = target.max(radius / 256.);
            let limit = 2. * min_r.atan();
            let steps = 48;
            for i in 0..steps {
                let angle = limit * i as f64 / steps as f64;
                let distance = (angle * 0.5).tan();
                let count = ((angle.sin() * 96.).ceil() as usize).max(1);
                for j in 0..count {
                    let (s, c) = (std::f64::consts::TAU * j as f64 / count as f64).sin_cos();
                    let p = Point2::new(distance * c, distance * s);
                    interior.push(Sample {
                        id: points.len(),
                        p,
                    });
                    points.push(eval(p)?);
                }
            }
        }
    }
    let mut patch = Patch::with_interior(&rings, [1.; 2], &interior)?;
    patch.refine(points, &face.loops, target, eval)?;
    let mut tris = patch.global();
    orient(&mut tris, &face.loops).then_some(tris)
}

/// A conical face can have both a vertex loop at the tip and several
/// through-holes. Keep the tip as an interior sample in an axial projection.
/// The inverse chart is single valued on the positive-radius nappe.
pub(super) fn perforated_cone(
    face: &FaceBoundary,
    points: &mut Vec<Point3>,
    chord: f64,
) -> Option<Vec<Tri>> {
    let SurfaceHint::Cone(frame, r, slope) = face.surface else {
        return None;
    };
    if face.loops.len() < 3 || slope.abs() <= Precision::DEFAULT.angular() {
        return None;
    }
    let mut rings = Vec::new();
    let mut tips = Vec::new();
    let eval = |p: Point2| {
        let q = frame.to_world(Vec3::new(p.x, p.y, (p.x.hypot(p.y) - r) / slope));
        q.is_finite().then_some(q)
    };
    for ring in &face.loops {
        let mut samples = Vec::new();
        for &id in ring {
            let local = frame.to_local(points[id]);
            let p = Point2::new(local.x, local.y);
            if eval(p)?.distance(points[id]) > chord {
                return None;
            }
            samples.push(Sample { id, p });
        }
        if ring.len() == 1 {
            tips.extend(samples);
        } else {
            rings.push(samples);
        }
    }
    let [tip] = tips.as_slice() else { return None };
    let mut patch = Patch::with_interior(&rings, [1.; 2], &tips)?;
    patch.refine(points, &face.loops, chord, eval)?;
    let mut tris = patch.global();
    (tris.iter().any(|t| t.contains(&tip.id)) && orient(&mut tris, &face.loops)).then_some(tris)
}

/// A spun surface can be bounded by just two meridians. At either pole
/// the azimuth has no inverse. On a horn torus both poles can even be the
/// same XT vertex. Keep it shared and sample the intervening meridians.
pub(super) fn sector(face: &FaceBoundary, points: &mut Vec<Point3>) -> Option<Vec<Tri>> {
    use gensolid_math::{Sign, orient2d};
    use std::f64::consts::{PI, TAU};
    let [ring] = face.loops.as_slice() else {
        return None;
    };
    let spun = match &face.surface {
        SurfaceHint::Torus(_, major, minor)
            if (major - minor).abs() <= Precision::DEFAULT.linear() =>
        {
            false
        }
        s if s.kind() == 68 => true,
        _ => return None,
    };
    let coords = |t, angle| {
        if spun {
            Point2::new(t, angle)
        } else {
            Point2::new(angle, t)
        }
    };
    let mut poles = Vec::new();
    let mut samples = Vec::new();
    for (i, &id) in ring.iter().enumerate() {
        let uv = face.surface.project(points[id])?;
        let (t, a) = if spun { (uv.x, uv.y) } else { (uv.y, uv.x) };
        let opposite = face.surface.eval(coords(t, a + PI))?;
        if opposite.distance(points[id]) <= Precision::DEFAULT.linear() {
            poles.push(i);
        }
        samples.push((id, t, a));
    }
    let &[i, j] = poles.as_slice() else {
        return None;
    };
    let first = &samples[i + 1..j];
    let last = samples[j + 1..]
        .iter()
        .chain(&samples[..i])
        .rev()
        .copied()
        .collect::<Vec<_>>();
    if first.len() < 2 || last.len() < 2 {
        return None;
    }
    let (a, b) = (first[first.len() / 2].2, last[last.len() / 2].2);
    let direction = |t, s| orient2d(coords(t, 0.), coords(s, 0.), coords(t, 1.));
    let sign = direction(first[0].1, first[1].1)?;
    if sign == Sign::Zero {
        return None;
    }
    for (side, angle) in [(first, a), (last.as_slice(), b)] {
        for &(id, t, _) in side {
            if face.surface.eval(coords(t, angle))?.distance(points[id])
                > Precision::DEFAULT.linear()
            {
                return None;
            }
        }
        if side
            .windows(2)
            .any(|w| direction(w[0].1, w[1].1) != Some(sign))
        {
            return None;
        }
    }
    let sweep = if (sign == Sign::Negative) == face.reversed {
        (b - a).rem_euclid(TAU)
    } else {
        -(a - b).rem_euclid(TAU)
    };
    if sweep.abs() <= Precision::DEFAULT.angular() {
        return None;
    }
    let steps = ((sweep.abs() / TAU * 80.).ceil() as usize).max(2);
    if points.len() + steps * first.len() > 2_000_000 {
        return None;
    }
    let mut prev = first.iter().map(|s| s.0).collect::<Vec<_>>();
    let mut tris = Vec::new();
    for k in 1..=steps {
        let next = if k == steps {
            last.iter().map(|s| s.0).collect::<Vec<_>>()
        } else {
            let start = points.len();
            let angle = a + sweep * k as f64 / steps as f64;
            for &(_, t, _) in first {
                points.push(face.surface.eval(coords(t, angle))?);
            }
            (start..points.len()).collect()
        };
        tris.push([ring[i], prev[0], next[0]]);
        // Two source curves may have different sample counts. Advance by
        // relative index without inserting new vertices on either trim.
        let (mut u, mut v) = (0, 0);
        while u + 1 < prev.len() || v + 1 < next.len() {
            if v + 1 == next.len()
                || (u + 1 < prev.len()
                    && (u + 1) as u64 * (next.len() - 1) as u64
                        <= (v + 1) as u64 * (prev.len() - 1) as u64)
            {
                tris.push([prev[u], prev[u + 1], next[v]]);
                u += 1;
            } else {
                tris.push([prev[u], next[v + 1], next[v]]);
                v += 1;
            }
        }
        tris.push([prev[u], ring[j], next[v]]);
        prev = next;
    }
    orient(&mut tris, &face.loops).then_some(tris)
}

/// A periodic spline with many holes may have no straight seam through
/// the material. Embed the parameter annulus in the plane and invert the
/// polar chart at every refinement sample, preserving the actual spline.
pub(super) fn polar(face: &FaceBoundary, points: &mut Vec<Point3>, chord: f64) -> Option<Vec<Tri>> {
    use std::f64::consts::TAU;
    let [None, Some(period)] = face.surface.periods() else {
        return None;
    };
    if face.loops.len() < 2 {
        return None;
    }
    let mut winds = Vec::new();
    let mut rings = Vec::new();
    for ring in &face.loops {
        let mut samples = Vec::new();
        let mut angles = Vec::new();
        for &id in ring {
            let uv = face.surface.project(points[id])?;
            if uv.x <= Precision::DEFAULT.solver() {
                return None;
            }
            let theta = uv.y * TAU / period;
            let (s, c) = theta.sin_cos();
            samples.push(Sample {
                id,
                p: Point2::new(uv.x * c, uv.x * s),
            });
            angles.push(theta);
        }
        let winding = angles
            .iter()
            .zip(angles.iter().cycle().skip(1))
            .map(|(a, b)| ((a - b) / TAU).round() as i32)
            .sum::<i32>();
        if winding != 0 {
            winds.push(winding);
        }
        rings.push(samples);
    }
    if !matches!(winds.as_slice(), [1, -1] | [-1, 1]) {
        return None;
    }
    let mut patch = Patch::triangulate(&rings, [1.; 2])?;
    patch.refine(points, &face.loops, chord, |p| {
        let angle = p.y.atan2(p.x).rem_euclid(TAU);
        face.surface
            .eval(Point2::new(p.x.hypot(p.y), angle * period / TAU))
    })?;
    let mut tris = patch.global();
    orient(&mut tris, &face.loops).then_some(tris)
}
