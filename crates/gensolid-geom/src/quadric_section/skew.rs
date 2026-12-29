//! Oblique cylindrical cuts of a cone. In the cylinder frame the cone
//! axis has components (0,s,c). With x,y,h relative to the cone vertex,
//! (sy+ch)² = k²(x²+y²+h²), where k is the cosine of the semi-angle.
//! The quadratic discriminant divided by 4k² is m²y² - A x²,
//! A = k²-c² and m = sin(semi-angle).

use super::{Product, Wave, bad, positive, signed};
use gensolid_core::{Precision, Result};
use gensolid_math::{Frame, Interval as I, Vec3};

#[derive(Clone, Copy, Debug, PartialEq)]
enum Discriminant {
    Product(Product),
    Sum { x: f64, m: f64, side: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Skew {
    y: f64,
    h: f64,
    sc: f64,
    a: f64,
    k: f64,
    form: Discriminant,
}

impl Skew {
    pub fn new(
        frame: &Frame,
        r: f64,
        cone: &crate::Cone,
        seed: Vec3,
        p: &Precision,
    ) -> Result<Self> {
        let (radius, angle) = cone.shape();
        let z = cone.frame().z();
        let vertex = cone.frame().origin() - z * (radius / angle.tan());
        let v = frame.to_local(vertex);
        let (x, y, h) = (-v.x, -v.y, -v.z);
        let (m, k) = angle.sin_cos();
        let s = z.dot(frame.y());
        let c = z.dot(frame.z());
        let sc = s * c;
        let a = (k - c) * (k + c);
        let coeff = I::point(k).sqr() - I::point(c).sqr();
        let q = Self::reduced(seed, y, h, sc, a, k);
        let guard = I::point(p.angular());
        let form = if positive(coeff - guard) {
            let d = a.sqrt();
            let lo = Wave(m * y - d * x, -d * r, m * r);
            let hi = Wave(m * y + d * x, d * r, m * r);
            Discriminant::Product(Product::new([lo, hi], None, q, p)?)
        } else if positive(-coeff - guard) {
            signed(x.hypot(y) - r, p.linear())?;
            Discriminant::Sum {
                x,
                m,
                side: signed(q.z, p.solver())?,
            }
        } else {
            return Err(bad());
        };
        Ok(Self {
            y,
            h,
            sc,
            a,
            k,
            form,
        })
    }

    fn reduced(q: Vec3, y: f64, h: f64, sc: f64, a: f64, k: f64) -> Vec3 {
        Vec3::new(q.x, q.y, (a * (q.z + h) - sc * (q.y + y)) / k)
    }

    pub fn parameter(self, r: f64, q: Vec3) -> f64 {
        match self.form {
            Discriminant::Product(d) => {
                d.parameter(r, Self::reduced(q, self.y, self.h, self.sc, self.a, self.k))
            }
            Discriminant::Sum { .. } => q.y.atan2(q.x),
        }
    }

    pub fn eval(self, r: f64, t: f64) -> (f64, f64, f64, f64) {
        let (u, du, d, dd) = match self.form {
            Discriminant::Product(p) => p.eval(r, t),
            Discriminant::Sum { x, m, side } => {
                let (s, c) = t.sin_cos();
                let (x, y) = (x + r * c, self.y + r * s);
                let d = side * (m * m * y * y - self.a * x * x).sqrt();
                (t, 1., d, r * (m * m * y * c + self.a * x * s) / d)
            }
        };
        let (s, c) = u.sin_cos();
        let h = (self.sc * (self.y + r * s) + self.k * d) / self.a - self.h;
        let dh = (self.sc * r * c * du + self.k * dd) / self.a;
        (u, du, h, dh)
    }
}
