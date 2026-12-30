//! Position, velocity and acceleration of a cylindrical section whose
//! native parameter is the cylinder angle. Only regular height laws are
//! admitted, with the signed factor retained at a double root.
use super::height::Domain;
use super::{I, Law, QuadricSection, Wave, positive};
use gensolid_math::Point3;
use gensolid_math::Sign;
use std::f64::consts::TAU;

#[derive(Clone, Copy)]
struct Jet(I, I, I);

impl Jet {
    fn constant(a: f64) -> Self {
        Self(I::point(a), I::point(0.), I::point(0.))
    }
    fn scale(self, a: f64) -> Self {
        let a = I::point(a);
        Self(self.0 * a, self.1 * a, self.2 * a)
    }
    fn plus(self, rhs: Self) -> Self {
        Self(self.0 + rhs.0, self.1 + rhs.1, self.2 + rhs.2)
    }
    fn times(self, rhs: Self) -> Self {
        Self(
            self.0 * rhs.0,
            self.1 * rhs.0 + self.0 * rhs.1,
            self.2 * rhs.0 + I::point(2.) * self.1 * rhs.1 + self.0 * rhs.2,
        )
    }
    fn root(self) -> Option<Self> {
        if !positive(self.0) {
            return None;
        }
        let q = I::new(self.0.lo().sqrt().next_down(), self.0.hi().sqrt().next_up())?;
        let k = inverse(I::point(2.) * q)?;
        let d = self.1 * k;
        Some(Self(q, d, (self.2 - I::point(2.) * d.sqr()) * k))
    }
    fn reciprocal(self) -> Option<Self> {
        let q = inverse(self.0)?;
        let d = -self.1 * q.sqr();
        Some(Self(q, d, -q * (self.2 * q + I::point(2.) * self.1 * d)))
    }
}
fn inverse(x: I) -> Option<I> {
    if !positive(x) {
        return None;
    }
    I::new((1. / x.hi()).next_down(), (1. / x.lo()).next_up())
}

// On |x| < 1 adjacent partial sums of each alternating series bracket
// its value. Double the angle four times, then use the Lipschitz bound
// to cover the input window around its midpoint.
fn sin_cos(t: I) -> Option<(I, I)> {
    let mid = t.lo().midpoint(t.hi());
    if mid.abs() > 2. * TAU {
        return None;
    }
    let x = I::point(mid) * I::point(1. / 16.);
    let (mut s, mut c) = (x, I::point(1.));
    let (mut ds, mut dc) = (s, c);
    for j in 1..=10 {
        let n = f64::from(2 * j);
        ds = -ds * x.sqr() * inverse(I::point(n * (n + 1.)))?;
        dc = -dc * x.sqr() * inverse(I::point(n * (n - 1.)))?;
        if j == 10 {
            s = s.hull(s + ds);
            c = c.hull(c + dc);
        } else {
            s = s + ds;
            c = c + dc;
        }
    }
    for _ in 0..4 {
        (s, c) = (I::point(2.) * s * c, c.sqr() - s.sqr());
    }
    let h = t - I::point(mid);
    let slack = h.hull(-h);
    Some((s + slack, c + slack))
}

impl QuadricSection {
    pub(crate) fn angle_bounds(&self, t: I) -> Option<[[I; 3]; 3]> {
        let i = I::point;
        let (s, c) = sin_cos(t * i(self.direction))?;
        let (mut s, mut c) = (
            Jet(s, c * i(self.direction), -s),
            Jet(c, -s * i(self.direction), -c),
        );
        // An oval retraces the angular interval on the opposite height
        // sheet. Do not divide by the height at either turning point.
        let mut branch = None;
        if let Law::Product(product) = self.law
            && let Domain::Oval { lo, hi, .. } = product.height_law().2
        {
            branch = Some(match s.0.sign()? {
                Sign::Positive => 1.,
                Sign::Negative => -1.,
                _ => return None,
            });
            let u = Jet::constant(lo.midpoint(hi)).plus(c.scale((lo - hi) * 0.5));
            let (a, b) = sin_cos(u.0)?;
            s = Jet(a, b * u.1, b * u.2 - a * u.1.sqr());
            c = Jet(b, -a * u.1, -a * u.2 - b * u.1.sqr());
        }
        let x = c.scale(self.radius);
        let y = s.scale(self.radius);
        let z = match &self.law {
            Law::Product(product) => {
                let (waves, denominator, domain) = product.height_law();
                let side = match domain {
                    Domain::Full(side) => side,
                    Domain::Oval { .. } => branch?,
                };
                let [a, b] =
                    waves.map(|Wave(q, r, h)| Jet::constant(q).plus(c.scale(r)).plus(s.scale(h)));
                let mut square = a.times(b);
                if let Some(d) = denominator {
                    if !positive(i(d.inner)) {
                        return None;
                    }
                    let u = Jet::constant(d.d).plus(x);
                    let rho = u.times(u).plus(y.times(y)).root()?;
                    let w = rho
                        .plus(Jet::constant(d.outer))
                        .times(rho.plus(Jet::constant(d.inner)));
                    square = square.times(w.reciprocal()?);
                }
                square.root()?.scale(side)
            }
            Law::ParallelTouch(d, k) if positive(i(d.inner)) => {
                let u = Jet::constant(d.d).plus(x);
                let rho = u.times(u).plus(y.times(y)).root()?;
                let w = rho
                    .plus(Jet::constant(d.outer))
                    .times(rho.plus(Jet::constant(d.inner)));
                y.scale(*k)
                    .scale(2.)
                    .scale(d.d)
                    .times(w.root()?.reciprocal()?)
            }
            _ => return None,
        };
        let vec = |v: gensolid_math::Vec3| [v.x, v.y, v.z].map(i);
        let [a, b, c] = [self.frame.x(), self.frame.y(), self.frame.z()].map(vec);
        let origin = vec(self.frame.origin() - Point3::ORIGIN);
        let world = |p: I, q: I, r: I| std::array::from_fn(|j| a[j] * p + b[j] * q + c[j] * r);
        let u: [I; 3] = world(x.0, y.0, z.0);
        Some([
            std::array::from_fn(|j| u[j] + origin[j]),
            world(x.1, y.1, z.1),
            world(x.2, y.2, z.2),
        ])
    }
}
