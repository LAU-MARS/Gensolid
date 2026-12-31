//! A small rotation about a trimmed conic's midpoint can resolve opposing
//! support errors that a translation cannot. Neither the linearization nor
//! the sample locations are used for certification.
use super::*;
use std::ops::Range;

type Site = (Vec3, Range<usize>);

#[derive(Clone, Copy)]
struct Motion {
    shift: Vec3,
    spin: Vec3,
}

impl Motion {
    fn displacement(self, arm: Vec3) -> Vec3 {
        self.shift + self.spin.cross(arm)
    }

    // Project (shift, spin) onto one slab in the six-dimensional space
    // of infinitesimal motions. The arm is scaled by the arc's reach, so
    // both unknown vectors have units of length even for very short arcs.
    fn project(&mut self, arm: Vec3, normal: Vec3, d: f64, limit: f64) {
        let error = d - normal.dot(self.displacement(arm));
        let moment = arm.cross(normal);
        let step = (error - error.clamp(-limit, limit)) / (1. + moment.length_squared());
        self.shift += normal * step;
        self.spin += moment * step;
    }
}

fn solve(slabs: &Slabs, sites: &[Site], radius: f64, solver: f64) -> Result<Motion> {
    let half = slabs.0.iter().map(|s| s.1).fold(0., f64::max) * 0.5;
    let scale = sites.iter().map(|s| s.0.length()).fold(0., f64::max);
    if !strictly_less(half, radius) || !strictly_less(0., scale) || !scale.is_finite() {
        return Err(unresolved());
    }
    let mut candidate = Motion {
        shift: Vec3::ZERO,
        spin: Vec3::ZERO,
    };
    let mut limit = half.midpoint(radius);
    for _ in 0..6 {
        for _ in 0..32 {
            for (offset, rows) in sites {
                let arm = *offset / scale;
                for &(normal, d) in &slabs.0[rows.clone()] {
                    // Numerical projection can leave a tangential residual
                    // at solver precision. Its direction is not a support
                    // normal. Keep the displacement constraint and certify
                    // every support independently after the fit.
                    if d > solver {
                        candidate.project(arm, normal, d, limit);
                    }
                }
                // The original tube supplies an additional constraint.
                if let Some(dir) = candidate.displacement(arm).normalized(limit) {
                    candidate.project(arm, dir, 0., limit);
                }
            }
        }
        let next = limit.midpoint(radius);
        if sites.iter().all(|(offset, rows)| {
            let v = candidate.displacement(*offset / scale);
            v.length() < next
                && slabs.0[rows.clone()]
                    .iter()
                    .all(|&(n, d)| d <= solver || (d - n.dot(v)).abs() < next)
        }) {
            candidate.spin = candidate.spin / scale;
            return Ok(candidate);
        }
        limit = next;
    }
    Err(unresolved())
}

fn parameters(curve: &Curve) -> Result<(&Frame, f64, f64)> {
    match curve {
        Curve::Circle(c) => Ok((c.frame(), c.radius(), c.radius())),
        Curve::Ellipse(e) => Ok((e.frame(), e.radii().0, e.radii().1)),
        _ => Err(unresolved()),
    }
}

pub(super) fn propose(
    c: &Curve,
    pivot: Point3,
    slabs: &Slabs,
    sites: &[Site],
    radius: f64,
    p: &Precision,
) -> Result<Curve> {
    let motion = solve(slabs, sites, radius, p.solver())?;
    let (old, a, b) = parameters(c)?;
    let axis = motion.spin.normalized(0.).ok_or_else(unresolved)?;
    let (sin, cos) = motion.spin.length().sin_cos();
    let rotate = |v: Vec3| v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1. - cos));
    let origin = pivot + motion.shift + rotate(old.origin() - pivot);
    let frame = Frame::new(origin, rotate(old.z()), rotate(old.x()), p)?;
    match c {
        Curve::Circle(_) => Ok(Curve::Circle(Circle::new(frame, a, p)?)),
        Curve::Ellipse(_) => Ok(Curve::Ellipse(Ellipse::new(frame, a, b, p)?)),
        _ => Err(unresolved()),
    }
}

// Enclose the real sine and cosine without assuming correct rounding by
// libm. Evaluate the Taylor polynomial for exp(i*t/16) by Horner's rule.
// Both components of its order-16 remainder coefficient, after factoring
// out (t/16)^16 / 16!, are bounded by one. Double the angle four times.
pub(super) fn trig(t: f64) -> Result<(I, I)> {
    let x = I::point(t) * I::point(1. / 16.);
    let unit = I::new(-1., 1.).ok_or_else(unresolved)?;
    let (mut s, mut c) = (unit, unit);
    for j in (1..=16).rev() {
        let d = 1. / f64::from(j);
        let factor = x * I::new(d.next_down(), d.next_up()).ok_or_else(unresolved)?;
        (s, c) = (factor * c, I::point(1.) - factor * s);
    }
    for _ in 0..4 {
        (s, c) = (I::point(2.) * s * c, c.sqr() - s.sqr());
    }
    Ok((s, c))
}

fn dot(a: Vec3, b: Vec3) -> I {
    I::point(a.x) * I::point(b.x) + I::point(a.y) * I::point(b.y) + I::point(a.z) * I::point(b.z)
}

// Prove the stored conics have positively aligned tangents everywhere,
// then bound their difference D(t) at equal angle over the entire trim.
// Cancellation between a centre shift and a change of axes matters for
// short arcs. D'' contains only the two axis differences, so the chord
// error of D is bounded by their scaled norms times span^2 / 8.
pub(super) fn check(old: &Curve, new: &Curve, r: ParamRange, radius: f64) -> Result<()> {
    let (a, u, v) = parameters(old)?;
    let (b, x, y) = parameters(new)?;
    if u.to_bits() != x.to_bits() || v.to_bits() != y.to_bits() {
        return Err(unresolved());
    }
    let xx = dot(a.x(), b.x());
    let yy = dot(a.y(), b.y());
    let xy = dot(a.x(), b.y()) + dot(a.y(), b.x());
    if xx.sign() != Some(Sign::Positive)
        || (I::point(4.) * xx * yy - xy.sqr()).sign() != Some(Sign::Positive)
    {
        return Err(unresolved());
    }
    // A previous pure translation already has a stronger global bound.
    if check_conic(a, b, (u, v), radius).is_ok() {
        return Ok(());
    }
    let delta = |p: Vec3, q: Vec3| {
        [
            I::point(p.x) - I::point(q.x),
            I::point(p.y) - I::point(q.y),
            I::point(p.z) - I::point(q.z),
        ]
    };
    let norm = |[x, y, z]: [I; 3]| (x.sqr() + y.sqr() + z.sqr()).hi().sqrt().next_up();
    let d = delta(a.origin().to_vec(), b.origin().to_vec());
    let dx = delta(a.x(), b.x()).map(|q| q * I::point(u));
    let dy = delta(a.y(), b.y()).map(|q| q * I::point(v));
    let bend = I::point(norm(dx)) + I::point(norm(dy));
    let distance = |t| {
        let (s, c) = trig(t)?;
        let z = norm(std::array::from_fn(|k| d[k] + dx[k] * c + dy[k] * s));
        if !strictly_less(z, radius) {
            return Err(unresolved());
        }
        Ok(z)
    };
    let mut stack = vec![(r.lo, distance(r.lo)?, r.hi, distance(r.hi)?)];
    let mut budget = 256;
    while let Some((lo, l, hi, h)) = stack.pop() {
        let chord = bend * (I::point(hi) - I::point(lo)).sqr() * I::point(0.125);
        if strictly_less((I::point(l.max(h)) + chord).hi(), radius) {
            continue;
        }
        let mid = lo.midpoint(hi);
        if budget == 0 || !strictly_less(lo, mid) || !strictly_less(mid, hi) {
            return Err(unresolved());
        }
        budget -= 1;
        let m = distance(mid)?;
        stack.extend([(mid, m, hi, h), (lo, l, mid, m)]);
    }
    Ok(())
}

#[cfg(test)]
mod tests;
