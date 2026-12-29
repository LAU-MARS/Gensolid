//! Bounds for the first and second partials of a rational tensor product.
//! Differentiate its homogeneous control net and apply the quotient rule.
//! Translation by one original pole avoids an origin-dependent bound.
use super::super::restrict::same;
use super::{Support, coordinates, inv, magnitude};
use gensolid_core::{Error, Result};
use gensolid_geom::{BCurve, Curve, Surface};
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

fn spline(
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

pub(super) fn bounds(s: &Support, c: &BCurve) -> Result<Bounds> {
    let result = match s {
        Support::Surface(Surface::BSurface(bs)) => {
            let (nu, nv) = bs.counts();
            let (du, dv) = bs.degrees();
            let (ku, kv) = bs.knots();
            let (u, v) = bs.ranges();
            if c.points()
                .iter()
                .any(|p| p.x < u.lo || p.x > u.hi || p.y < v.lo || p.y > v.hi)
            {
                return Err(Error::unimplemented(
                    "XT fin exceeds the spline support domain",
                ));
            }
            spline(bs.points(), bs.weights(), [nu, nv], [du, dv], [ku, kv])?
        }
        Support::Sweep(profile, axis) => {
            let (first, second) = match profile {
                Curve::Line(_) => (1., 0.),
                Curve::Circle(arc) => (arc.radius(), arc.radius()),
                Curve::Ellipse(e) => (e.radii().0, e.radii().0),
                Curve::BCurve(b) => {
                    let r = b.range();
                    if c.points().iter().any(|p| p.x < r.lo || p.x > r.hi) {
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
            [first, axis.length().next_up(), second, 0., 0.]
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
    let crosses = |knots: &[f64], degree: usize, x: f64, y: f64| {
        let start = knots.partition_point(|&k| k <= x.min(y));
        let end = knots.partition_point(|&k| k < x.max(y));
        start < end
            && knots[start..end]
                .windows(degree)
                .any(|w| same(w[0], w[degree - 1]))
    };
    match s {
        Support::Surface(Surface::BSurface(s)) => {
            let (u, v) = s.knots();
            let (p, q) = s.degrees();
            crosses(u, p, a.x, b.x) || crosses(v, q, a.y, b.y)
        }
        Support::Sweep(Curve::BCurve(bc), _) => crosses(bc.knots(), bc.degree(), a.x, b.x),
        _ => false,
    }
}
