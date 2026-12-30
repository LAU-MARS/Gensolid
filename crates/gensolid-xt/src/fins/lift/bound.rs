//! Bounds for the first and second partials of a rational tensor product.
//! Differentiate its homogeneous control net and apply the quotient rule.
//! Translation by one original pole avoids an origin-dependent bound.
use super::super::restrict::same;
use super::{Support, coordinates, inv, magnitude};
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{BCurve, Curve, ParamRange, Surface};
use gensolid_math::{Interval as I, Point3};

type Control = [I; 4];
pub(super) type Bounds = [f64; 5];

struct Net<'a> {
    controls: Vec<Control>,
    knots: [&'a [f64]; 2],
    degrees: [usize; 2],
    counts: [usize; 2],
}

impl Net<'_> {
    fn derivative(&self, axis: usize) -> Result<Net<'_>> {
        let degree = self.degrees[axis];
        if degree == 0 {
            return Ok(Net {
                controls: vec![[I::point(0.); 4]; self.controls.len()],
                ..*self
            });
        }
        let mut knots = self.knots;
        let mut counts = self.counts;
        let mut degrees = self.degrees;
        let k = knots[axis];
        knots[axis] = &k[1..k.len() - 1];
        counts[axis] -= 1;
        degrees[axis] -= 1;
        let stride = if axis == 0 { self.counts[1] } else { 1 };
        let mut factors = Vec::with_capacity(counts[axis]);
        for i in 0..counts[axis] {
            let width = I::point(k[i + degree + 1]) - I::point(k[i + 1]);
            // A repeated knot gives a zero-support derivative basis.
            // First-order jumps are dealt with in crosses_join.
            if same(k[i + degree + 1], k[i + 1]) {
                factors.push(I::point(0.));
                continue;
            }
            factors.push(I::point(degree as f64) * inv(width)?);
        }
        let mut controls = Vec::with_capacity(counts[0] * counts[1]);
        for i in 0..counts[0] {
            for j in 0..counts[1] {
                let id = i * self.counts[1] + j;
                let f = factors[if axis == 0 { i } else { j }];
                controls.push(std::array::from_fn(|c| {
                    (self.controls[id + stride][c] - self.controls[id][c]) * f
                }));
            }
        }
        Ok(Net {
            controls,
            knots,
            degrees,
            counts,
        })
    }

    fn maxima(&self) -> (I, I) {
        let mut xyz = 0f64;
        let mut w = 0f64;
        for p in &self.controls {
            xyz = xyz.max((p[0].sqr() + p[1].sqr() + p[2].sqr()).hi().sqrt().next_up());
            w = w.max(magnitude(p[3]));
        }
        (I::point(xyz), I::point(w))
    }
}

pub(crate) fn spline(
    points: &[Point3],
    weights: Option<&[f64]>,
    counts: [usize; 2],
    degrees: [usize; 2],
    knots: [&[f64]; 2],
) -> Result<Bounds> {
    for (axis, k) in knots.iter().enumerate() {
        let d = degrees[axis];
        if d > 0
            && k.windows(d + 1)
                .any(|w| w[0] > k[d] && w[0] < k[counts[axis]] && same(w[0], w[d]))
        {
            return Err(Error::unimplemented("discontinuous XT spline support"));
        }
    }
    let reference = coordinates(points[0]);
    let mut controls = Vec::with_capacity(points.len());
    let mut min = f64::INFINITY;
    let mut radius = 0.0f64;
    for (i, &p) in points.iter().enumerate() {
        let w = weights.map_or(1., |w| w[i]);
        min = min.min(w);
        let q = coordinates(p);
        let [x, y, z] = std::array::from_fn(|i| q[i] - reference[i]);
        radius = radius.max((x.sqr() + y.sqr() + z.sqr()).hi().sqrt().next_up());
        let w = I::point(w);
        controls.push([x * w, y * w, z * w, w]);
    }
    let net = Net {
        controls,
        knots,
        degrees,
        counts,
    };
    let u = net.derivative(0)?;
    let v = net.derivative(1)?;
    let divisor = inv(I::point(min))?;
    let r = I::point(radius);
    let (au, wu) = u.maxima();
    let (av, wv) = v.maxima();
    let ru = (au + r * wu) * divisor;
    let rv = (av + r * wv) * divisor;
    let second = |n: Net<'_>, terms: I| {
        let (a, w) = n.maxima();
        ((a + w * r + terms) * divisor).hi()
    };
    let uu = second(u.derivative(0)?, I::point(2.) * wu * ru);
    let uv = second(u.derivative(1)?, wu * rv + wv * ru);
    let vv = second(v.derivative(1)?, I::point(2.) * wv * rv);
    Ok([ru.hi(), rv.hi(), uu, uv, vv])
}

/// Periodic spline constructors verify each seam up to linear precision.
/// A hull narrower than two periods crosses at most two copies of the
/// seam on the straight path joining any two of its points. Reserve both
/// jumps for the distance to the chord (a convex combination of the
/// distances to its endpoints), in addition to the smooth derivative bound.
pub(super) fn seam_cost(s: &Support, c: &BCurve, p: &Precision) -> Result<f64> {
    let (u, v) = match s {
        Support::Surface(Surface::BSurface(patch)) => patch.ranges(),
        Support::Sweep(Curve::BCurve(b), _) | Support::Spin(Curve::BCurve(b), ..) => {
            (b.range(), ParamRange::UNBOUNDED)
        }
        _ => return Ok(0.),
    };
    let mut cost = 0.;
    for (axis, r) in [u, v].into_iter().enumerate().filter(|(_, r)| r.periodic) {
        let (lo, hi) = c
            .points()
            .iter()
            .map(|q| if axis == 0 { q.x } else { q.y })
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
                (l.min(x), h.max(x))
            });
        if lo < r.lo || hi > r.hi {
            let period = I::point(r.hi) - I::point(r.lo);
            if (period * I::point(2.) - (I::point(hi) - I::point(lo))).sign()
                != Some(gensolid_math::Sign::Positive)
            {
                return Err(Error::unimplemented(
                    "XT trace exceeds periodic support limits",
                ));
            }
            cost = (I::point(cost) + I::point(p.linear()) * I::point(2.)).hi();
        }
    }
    Ok(cost)
}

pub(super) fn bounds(s: &Support, c: &BCurve) -> Result<Bounds> {
    let result = match s {
        Support::Surface(Surface::Offset(offset)) => {
            let (u, v) = offset.ranges();
            if c.points()
                .iter()
                .any(|q| q.x < u.lo || q.x > u.hi || q.y < v.lo || q.y > v.hi)
            {
                return Err(Error::unimplemented("XT fin exceeds the offset domain"));
            }
            offset.derivative_bounds()
        }
        Support::Surface(Surface::RollingBall(ball)) => {
            let (_, v) = ball.ranges();
            if c.points().iter().any(|q| q.y < v.lo || q.y > v.hi) {
                return Err(Error::unimplemented(
                    "XT fin exceeds the blend contact range",
                ));
            }
            ball.trace_bounds()?
        }
        Support::Surface(Surface::BSurface(bs)) => {
            let (nu, nv) = bs.counts();
            let (du, dv) = bs.degrees();
            let (ku, kv) = bs.knots();
            let (u, v) = bs.ranges();
            if c.points().iter().any(|p| {
                (!u.periodic && (p.x < u.lo || p.x > u.hi))
                    || (!v.periodic && (p.y < v.lo || p.y > v.hi))
            }) {
                return Err(Error::unimplemented(
                    "XT fin exceeds the spline support domain",
                ));
            }
            spline(bs.points(), bs.weights(), [nu, nv], [du, dv], [ku, kv])?
        }
        Support::Sweep(profile, axis) | Support::Spin(profile, _, axis) => {
            let (first, second) = match profile {
                Curve::Line(_) => (1., 0.),
                Curve::Ray(r) => {
                    let span = r.range();
                    if c.points().iter().any(|q| q.x < span.lo || q.x > span.hi) {
                        return Err(Error::unimplemented("XT fin exceeds the spin ray domain"));
                    }
                    (1., 0.)
                }
                Curve::Circle(arc) => (arc.radius(), arc.radius()),
                Curve::Ellipse(e) => (e.radii().0, e.radii().0),
                Curve::ConicArc(a) => {
                    let r = profile.range();
                    if c.points().iter().any(|q| q.x < r.lo || q.x > r.hi) {
                        return Err(Error::unimplemented("XT fin exceeds the conic arc domain"));
                    }
                    let radius = a.ellipse().radii().0;
                    (radius, radius)
                }
                Curve::BCurve(b) => {
                    let r = b.range();
                    if !r.periodic && c.points().iter().any(|p| p.x < r.lo || p.x > r.hi) {
                        return Err(Error::unimplemented("XT fin exceeds the sweep domain"));
                    }
                    let d = spline(
                        b.points(),
                        b.weights(),
                        [b.points().len(), 1],
                        [b.degree(), 0],
                        [b.knots(), &[]],
                    )?;
                    (d[0], d[2])
                }
                _ => {
                    return Err(Error::unimplemented(
                        "XT fin sweep profile derivative bounds",
                    ));
                }
            };
            if let Support::Spin(_, origin, _) = s {
                // S(u,v) = O + R(v)(C(u)-O). Angular differentiation is
                // a cross product with the unit axis. Bound its lever arm
                // by the convex hull for positive-weight spline profiles.
                let radius = |q: Point3| super::distance(*origin, q);
                let reach = match profile {
                    Curve::Line(_) | Curve::Ray(_) => c
                        .points()
                        .iter()
                        .map(|q| radius(profile.eval(q.x).point))
                        .fold(0., f64::max),
                    Curve::Circle(a) => (radius(a.frame().origin()) + a.radius()).next_up(),
                    Curve::Ellipse(a) => (radius(a.frame().origin()) + a.radii().0).next_up(),
                    Curve::ConicArc(a) => {
                        (radius(a.ellipse().frame().origin()) + a.ellipse().radii().0).next_up()
                    }
                    Curve::BCurve(b) => b.points().iter().copied().map(radius).fold(0., f64::max),
                    _ => return Err(Error::unimplemented("XT revolution profile bounds")),
                };
                [first, reach, second, first, reach]
            } else {
                [first, axis.length().next_up(), second, 0., 0.]
            }
        }
        Support::Surface(Surface::Cylinder(s)) => [s.radius(), 1., s.radius(), 0., 0.],
        Support::Surface(Surface::Cone(s)) => {
            let (rad, angle) = s.shape();
            let d = angle.tan();
            let r = c
                .points()
                .iter()
                .map(|p| magnitude(I::point(rad) + I::point(p.y) * I::point(d)))
                .fold(0., f64::max);
            [
                r,
                (I::point(1.) + I::point(d).sqr()).hi().sqrt().next_up(),
                r,
                d,
                0.,
            ]
        }
        Support::Surface(Surface::Torus(s)) => {
            let (a, b) = s.radii();
            [(a + b).next_up(), b, (a + b).next_up(), b, b]
        }
        Support::Surface(Surface::Spindle(s)) => {
            let (a, b) = s.radii();
            [(a + b).next_up(), b, (a + b).next_up(), b, b]
        }
        Support::Surface(Surface::Sphere(s)) => [s.radius(); 5],
        _ => return Err(Error::unimplemented("unknown XT fin lift bound")),
    };
    if result.iter().any(|d| !d.is_finite()) {
        return Err(Error::unimplemented("nonfinite XT fin partial derivatives"));
    }
    Ok(result)
}

pub(super) fn crosses_join(s: &Support, c: &BCurve) -> bool {
    let a = c.points()[0];
    let b = c.points()[c.points().len() - 1];
    let crosses = |knots: &[f64], degree: usize, x: f64, y: f64, r: ParamRange| {
        // A wrapped chord that straddles the seam can turn a corner.
        // Otherwise test crease multiplicities on the translated span.
        let (x, y) = if r.periodic && (x.min(y) < r.lo || x.max(y) > r.hi) {
            let a = r.normalize(x.min(y));
            let b = r.normalize(x.max(y));
            if (I::point(x.max(y)) - I::point(x.min(y))).hi()
                >= (I::point(r.hi) - I::point(r.lo)).lo()
                || a > b
            {
                return true;
            }
            (a, b)
        } else {
            (x, y)
        };
        let start = knots.partition_point(|&k| k <= x.min(y));
        let end = knots.partition_point(|&k| k < x.max(y));
        start < end
            && knots[start..end]
                .windows(degree)
                .any(|w| same(w[0], w[degree - 1]))
    };
    match s {
        Support::Surface(Surface::Offset(offset)) => offset.crosses_join(a, b),
        Support::Surface(Surface::RollingBall(ball)) => ball.crosses_join(a.x, b.x),
        Support::Surface(Surface::BSurface(s)) => {
            let (u, v) = s.knots();
            let (p, q) = s.degrees();
            crosses(u, p, a.x, b.x, s.ranges().0) || crosses(v, q, a.y, b.y, s.ranges().1)
        }
        Support::Sweep(Curve::BCurve(bc), _) | Support::Spin(Curve::BCurve(bc), ..) => {
            crosses(bc.knots(), bc.degree(), a.x, b.x, bc.range())
        }
        _ => false,
    }
}
