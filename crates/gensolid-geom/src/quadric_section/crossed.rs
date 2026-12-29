//! Cylinder orthogonal to a ring torus with distinct projected tube
//! heights. X and Y are cylinder coordinates, U and V are tube coordinates.
//! The two circles X²+Y² = r², U²+V² = a² share a height V=Y+y.
use super::{bad, positive, signed};
use gensolid_core::{Precision, Result};
use gensolid_math::{Interval as I, Vec3};

#[derive(Clone, Copy, Debug, PartialEq)]
enum Orbit {
    Cylinder(f64),
    Tube(f64),
    Overlap { direction: f64, width: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Crossed {
    major: f64,
    tube: f64,
    x: f64,
    y: f64,
    orbit: Orbit,
    side: f64,
}

impl Crossed {
    pub fn new(
        r: f64,
        major: f64,
        tube: f64,
        x: f64,
        y: f64,
        q: Vec3,
        p: &Precision,
    ) -> Result<Self> {
        let guard = I::point(p.linear());
        let sum = I::point(r) + I::point(tube);
        let diff = I::point(r) - I::point(tube);
        let off = I::point(y.abs());
        let side = signed(q.z, p.linear())?;
        let orbit = if positive(-diff - off - guard) {
            Orbit::Cylinder(signed((q.x + x).hypot(q.z) - major, p.linear())?)
        } else if positive(diff - off - guard) {
            Orbit::Tube(signed(q.x, p.linear())?)
        } else if positive(sum - off - guard)
            && positive((off - guard).sqr() - diff.sqr())
            && positive(off - guard)
        {
            Orbit::Overlap {
                direction: signed(y, p.linear())?,
                width: r + tube - y.abs(),
            }
        } else {
            return Err(bad());
        };
        // The vector (±X-U,V-Y) is the sum of vectors of lengths r
        // and a. Thus |±X-U|² <= (r+a)²-y² over the entire orbit.
        let margin = I::point(major) - I::point(x.abs()) - guard;
        if !(positive(margin) && positive(margin.sqr() + off.sqr() - sum.sqr())) {
            // On the outer side of a larger tube the reverse triangle
            // inequality also gives U-|X| >= sqrt((a-r)²-y²).
            let outer = matches!(orbit,Orbit::Cylinder(k) if k.is_sign_positive());
            if !outer || !positive(diff.sqr() - off.sqr() - margin.sqr()) {
                return Err(bad());
            }
        }
        Ok(Self {
            major,
            tube,
            x,
            y,
            orbit,
            side,
        })
    }

    pub fn parameter(self, r: f64, q: Vec3) -> f64 {
        let u = (q.x + self.x).hypot(q.z) - self.major;
        match self.orbit {
            Orbit::Cylinder(_) => q.y.atan2(q.x),
            Orbit::Tube(_) => (q.y + self.y).atan2(u),
            Orbit::Overlap { direction, .. } => {
                let s = q.x / (r - direction * q.y).sqrt();
                let c = u / (self.tube + direction * (q.y + self.y)).sqrt();
                s.atan2(c)
            }
        }
    }

    pub fn eval(self, r: f64, t: f64) -> (Vec3, Vec3) {
        let a = self.tube;
        let (s, c) = t.sin_cos();
        let (x, y, u, dx, dy, du) = match self.orbit {
            Orbit::Cylinder(side) => {
                let v = self.y + r * s;
                let u = side * ((a - v) * (a + v)).sqrt();
                (r * c, r * s, u, -r * s, r * c, -v * r * c / u)
            }
            Orbit::Tube(side) => {
                let y = a * s - self.y;
                let x = side * ((r - y) * (r + y)).sqrt();
                (x, y, a * c, -y * a * c / x, a * c, -a * s)
            }
            Orbit::Overlap { direction, width } => {
                // Alternate the two square root signs at the opposite
                // limits of the common height interval.
                let y = direction * (width * s * s - r);
                let dy = direction * 2. * width * s * c;
                let ax = (r - direction * y).sqrt();
                let au = (a + direction * (y + self.y)).sqrt();
                let scale = width.sqrt();
                (
                    scale * s * ax,
                    y,
                    scale * c * au,
                    scale * (c * ax - direction * s * dy / (2. * ax)),
                    dy,
                    scale * (-s * au + direction * c * dy / (2. * au)),
                )
            }
        };
        let rho = self.major + u;
        let offset = x + self.x;
        let h = self.side * ((rho - offset) * (rho + offset)).sqrt();
        let dh = (rho * du - offset * dx) / h;
        (Vec3::new(x, y, h), Vec3::new(dx, dy, dh))
    }
}
