//! A circular generator q(u) of the cylinder cuts its second support at
//! heights satisfying h² = f(u)g(u)/w(u). Both f and g are linear in sin
//! and cos. Their positive intervals give the complete regular component.

use super::{bad, positive, signed};
use gensolid_core::{Precision, Result};
use gensolid_math::{Interval as I, Vec3};
use std::f64::consts::{PI, TAU};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Wave(pub f64, pub f64, pub f64);

impl Wave {
    fn value(self, s: f64, c: f64) -> (f64, f64) {
        let Self(a, b, d) = self;
        (a + b * c + d * s, d * c - b * s)
    }

    // Open positive interval around a witness, or None if positive on S¹.
    fn span(self, seed: f64, p: &Precision) -> Result<Option<[f64; 2]>> {
        let Self(a, b, d) = self;
        let m2 = I::point(b).sqr() + I::point(d).sqr();
        let a = I::point(a);
        if positive(a) && positive(a.sqr() - m2) {
            return Ok(None);
        }
        if !positive(m2 - a.sqr()) {
            return Err(bad());
        }
        let center = seed + (d.atan2(b) - seed + PI).rem_euclid(TAU) - PI;
        let half = (-self.0 / b.hypot(d)).acos();
        let ends = [center - half, center + half];
        if !positive(I::point(seed) - I::point(ends[0]) - I::point(p.angular()))
            || !positive(I::point(ends[1]) - I::point(seed) - I::point(p.angular()))
        {
            return Err(bad());
        }
        Ok(Some(ends))
    }
}

/// For a ring torus, both radial limits are positive. For a spindle,
/// only the outer one is a possible turn on the selected sheet.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Denominator {
    pub d: f64,
    pub inner: f64,
    pub outer: f64,
}
impl Denominator {
    fn eval(self, r: f64, s: f64, c: f64) -> (f64, f64) {
        let rho = (self.d + r * c).hypot(r * s);
        let dr = -self.d * r * s / rho;
        if !positive(I::point(self.inner)) {
            let gap = rho - self.inner;
            return (
                (rho + self.outer) / gap,
                -dr * (self.outer + self.inner) / (gap * gap),
            );
        }
        (
            (rho + self.outer) * (rho + self.inner),
            dr * (2. * rho + self.inner + self.outer),
        )
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Domain {
    Full(f64),
    Oval {
        lo: f64,
        hi: f64,
        first: usize,
        last: usize,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Product {
    factors: [Wave; 2],
    denominator: Option<Denominator>,
    domain: Domain,
}

impl Product {
    pub(super) fn height_law(self) -> ([Wave; 2], Option<Denominator>, Domain) {
        (self.factors, self.denominator, self.domain)
    }

    // For signed meridian centre R and radius m, put L=R-m, H=R+m.
    // The selected sheet satisfies rho>0 and z²=(H-rho)(rho-L).
    // Here L<=0, so squaring the inner limit could create a spurious
    // turn at -L. Rationalize only H-rho and keep rho-L positive.
    pub(super) fn spindle(
        d: f64,
        r: f64,
        major: f64,
        minor: f64,
        seed: Vec3,
        p: &Precision,
    ) -> Result<Self> {
        let i = I::point;
        let gap = i(d) - i(r);
        let a = if positive(gap) { gap } else { -gap };
        let b = i(d) + i(r);
        let lo = i(major) - i(minor);
        let hi = i(major) + i(minor);
        let guard = i(p.linear());
        // rho spans [a,b]. Exclude poles, disjoint supports, and the
        // two grazing cases where H is an extremum of rho.
        if !positive(a - guard) || !positive(hi - a - guard) {
            return Err(bad());
        }
        // m² |n_c × n_s|² = z² + (rho-R)² (d sin u / rho)².
        // On complete height branches z alone separates the normals.
        // For an oval split at k=(a+H)/2>R. Above k use the radial
        // term with (2dr sin u)²=(b²-rho²)(rho²-a²).
        let threshold = (i(minor) * i(p.angular())).sqr();
        let outer = major + minor;
        let domain = if positive(hi - b - guard) {
            if !positive((hi - b) * (a - lo) - threshold) {
                return Err(bad());
            }
            Domain::Full(signed(seed.z, p.linear())?)
        } else {
            let k = (a + hi) * i(0.5);
            if !positive(b - hi - guard)
                || !positive((hi - k) * (a - lo) - threshold)
                || !positive(
                    (k - i(major)).sqr() * (b.sqr() - hi.sqr()) * (k.sqr() - a.sqr())
                        - threshold * (i(2.) * i(r) * hi).sqr(),
                )
            {
                return Err(bad());
            }
            // acos of the expanded wave loses the small angular width
            // when the cylinder radius dwarfs the spindle. Solve for
            // tan(half/2) using the two factored squared radial gaps.
            let near = (d - r).abs();
            let far = d + r;
            let half = 2.
                * ((outer - near) * (outer + near))
                    .sqrt()
                    .atan2(((far - outer) * (far + outer)).sqrt());
            let angle = seed.y.abs().atan2(-seed.x);
            if !positive(i(half) - i(angle) - i(p.angular())) {
                return Err(bad());
            }
            Domain::Oval {
                lo: PI - half,
                hi: PI + half,
                first: 0,
                last: 0,
            }
        };
        let denominator = Denominator {
            d,
            inner: major - minor,
            outer,
        };
        let wave = Wave((outer - d) * (outer + d) - r * r, -2. * d * r, 0.);
        Ok(Self {
            factors: [wave, Wave(1., 0., 0.)],
            denominator: Some(denominator),
            domain,
        })
    }

    pub fn new(
        factors: [Wave; 2],
        denominator: Option<Denominator>,
        seed: Vec3,
        p: &Precision,
    ) -> Result<Self> {
        let angle = seed.y.atan2(seed.x);
        let [x, y] = factors;
        let a = x.span(angle, p)?;
        let b = y.span(angle, p)?;
        let domain = match (a, b) {
            (None, None) => Domain::Full(signed(seed.z, p.linear())?),
            (Some([lo, hi]), None) => Domain::Oval {
                lo,
                hi,
                first: 0,
                last: 0,
            },
            (None, Some([lo, hi])) => Domain::Oval {
                lo,
                hi,
                first: 1,
                last: 1,
            },
            (Some(a), Some(b)) => {
                // Distinct simple end roots. A common root could be a cusp.
                let first = usize::from(signed(a[0] - b[0], p.angular())?.is_sign_negative());
                let last = usize::from(signed(a[1] - b[1], p.angular())?.is_sign_positive());
                Domain::Oval {
                    lo: [a, b][first][0],
                    hi: [a, b][last][1],
                    first,
                    last,
                }
            }
        };
        Ok(Self {
            factors,
            denominator,
            domain,
        })
    }

    pub fn parameter(self, r: f64, q: Vec3) -> f64 {
        let u = q.y.atan2(q.x);
        match self.domain {
            Domain::Full(_) => u,
            Domain::Oval { lo, hi, .. } => {
                let mid = (lo + hi) * 0.5;
                let half = (hi - lo) * 0.5;
                let delta = (u - mid + PI).rem_euclid(TAU) - PI;
                let c = (-delta / half).clamp(-1., 1.);
                let s = ((1. - c) * (1. + c)).sqrt().copysign(q.z);
                let t = s.atan2(c);
                // At a turn the azimuth has only second-order sensitivity.
                // Correct its rounded inverse with the signed height, whose
                // derivative stays nonzero there.
                let (_, du, h, dh) = self.eval(r, t);
                let denom = (r * du).powi(2) + dh * dh;
                t + (q.z - h) * dh / denom
            }
        }
    }

    // Returns azimuth, derivative of azimuth, height, derivative of height.
    pub fn eval(self, r: f64, t: f64) -> (f64, f64, f64, f64) {
        let (u, du) = match self.domain {
            Domain::Full(_) => (t, 1.),
            Domain::Oval { lo, hi, .. } => {
                let half = (hi - lo) * 0.5;
                ((lo + hi) * 0.5 - half * t.cos(), half * t.sin())
            }
        };
        let (s, c) = u.sin_cos();
        if let Domain::Full(side) = self.domain
            && let Some(d) = self.denominator
            && !positive(I::point(d.inner))
        {
            // No turns to cancel. Use the unsquared meridian equation
            // directly when the gap to the outer radius is small.
            let rho = (d.d + r * c).hypot(r * s);
            let h = side * ((d.outer - rho) * (rho - d.inner)).sqrt();
            let dr = -d.d * r * s / rho;
            return (u, du, h, (0.5 * (d.outer + d.inner) - rho) * dr / h);
        }
        let [(x, dx), (y, dy)] = self.factors.map(|f| f.value(s, c));
        let (w, dw) = self.denominator.map_or((1., 0.), |d| d.eval(r, s, c));
        let (h, dh) = match self.domain {
            Domain::Full(side) => {
                let root = side * (x * y / w).sqrt();
                (
                    root,
                    ((dx * y + x * dy) - root * root * dw) / (2. * root * w),
                )
            }
            Domain::Oval {
                lo,
                hi,
                first,
                last,
            } => {
                // u-lo = width sin²(t/2), hi-u = width cos²(t/2).
                // Cancel the two endpoint zeros analytically before taking
                // the square root. The tangent stays finite at both turns.
                let width = hi - lo;
                let (st, ct) = (t * 0.5).sin_cos();
                let left = width * st * st;
                let right = width * ct * ct;
                let sinc = |x: f64| if x.is_normal() { x.sin() / x } else { 1. };
                let a = sinc(left * 0.5);
                let b = sinc(right * 0.5);
                let ratio = if first == last {
                    let Wave(_, v, z) = self.factors[first];
                    v.hypot(z) * 0.5 * a * b * [x, y][1 - first]
                } else {
                    // f(u)-f(lo)=2 sin((u-lo)/2) f'((u+lo)/2).
                    let (sl, cl) = (lo + left * 0.5).sin_cos();
                    let (sh, ch) = (hi - right * 0.5).sin_cos();
                    -a * b
                        * self.factors[first].value(sl, cl).1
                        * self.factors[last].value(sh, ch).1
                };
                let scale = (ratio / w).sqrt();
                let root = du * scale;
                (
                    root,
                    ((dx * y + x * dy) - root * root * dw) / (2. * scale * w),
                )
            }
        };
        (u, du, h, dh)
    }
}

pub(super) fn parallel_touch(d: Denominator, r: f64, sign: f64, t: f64) -> (f64, f64) {
    let (s, c) = t.sin_cos();
    let (w, dw) = d.eval(r, s, c);
    let factor = sign * 2. * d.d * r / w.sqrt();
    (factor * s, factor * (c - s * dw / (2. * w)))
}
