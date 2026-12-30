//! Interval enclosure of position, velocity and acceleration on a complete
//! cylinder section. The rational half-circle coordinate only selects the
//! interval; derivatives are with respect to the original section angle.
use super::{Branch, CylinderSection, Interval as I, Point3, Sign, coords, dot};

type V = [I; 3];

fn add(a: V, b: V) -> V {
    std::array::from_fn(|k| a[k] + b[k])
}
fn sub(a: V, b: V) -> V {
    std::array::from_fn(|k| a[k] - b[k])
}
fn scale(x: V, t: I) -> V {
    x.map(|q| q * t)
}

fn inverse(x: I) -> Option<I> {
    match x.sign()? {
        Sign::Positive | Sign::Negative => {
            I::new((1. / x.hi()).next_down(), (1. / x.lo()).next_up())
        }
        Sign::Zero => None,
    }
}

// Differentiate h * h = f twice, keeping a strictly positive root.
fn root([f, d, dd]: [I; 3]) -> Option<[I; 3]> {
    if f.sign() != Some(Sign::Positive) {
        return None;
    }
    let h = I::new(f.lo().sqrt().next_down(), f.hi().sqrt().next_up())?;
    let inv = inverse(h)?;
    let dh = d * inv * I::point(0.5);
    Some([h, dh, (dd * I::point(0.5) - dh.sqr()) * inv])
}

impl CylinderSection {
    pub(crate) fn half_circle_bounds(&self, t: I, other: bool) -> Option<[V; 3]> {
        let i = I::point;
        let one = i(1.);
        let two = i(2.);
        let factor = i(if other { -1. } else { 1. }) * inverse(one + t.sqr())?;
        let (s, c) = (two * t * factor, (one - t.sqr()) * factor);
        let (a, b) = (self.small.frame(), self.large.frame());
        let (r, big) = (i(self.small.radius()), i(self.large.radius()));
        let (origin, offset) = (
            coords(a.origin() - Point3::ORIGIN),
            coords(b.origin() - Point3::ORIGIN),
        );
        let (n, w) = (coords(self.normal), coords(self.along));
        let (mut base, y) = match self.branch {
            Branch::Through { root_sign } => {
                let x = coords(a.x());
                let y = coords(a.y());
                let radial = scale(add(scale(x, c), scale(y, s)), r);
                let velocity = scale(sub(scale(y, c), scale(x, s)), r);
                let base = [add(origin, radial), velocity, radial.map(|k| -k)];
                let q = dot(sub(base[0], offset), n);
                let dq = dot(base[1], n);
                let ddq = dot(base[2], n);
                let h = root([
                    big.sqr() - q.sqr(),
                    -two * q * dq,
                    -two * (dq.sqr() + q * ddq),
                ])?;
                (base, h.map(|k| k * i(root_sign)))
            }
            Branch::Oval {
                distance,
                span,
                transverse,
            } => {
                let (d, k) = (i(distance), i(span));
                let x = d - r + k * s.sqr();
                let dx = two * k * s * c;
                let ddx = two * k * (c.sqr() - s.sqr());
                let [a, da, dda] = root([d + r - x, -dx, -ddx])?;
                let [b, db, ddb] = root([big + x, dx, ddx])?;
                let m = root([k, i(0.), i(0.)])?[0];
                let transverse = coords(transverse);
                let plane = |u, v| add(scale(n, u), scale(transverse, m * v));
                (
                    [
                        add(origin, plane(x - d, s * a)),
                        plane(dx, c * a + s * da),
                        plane(ddx, s * (dda - a) + two * c * da),
                    ],
                    [
                        m * c * b,
                        m * (c * db - s * b),
                        m * (c * (ddb - b) - two * s * db),
                    ],
                )
            }
            Branch::Terminated { .. } => return None,
        };
        let slope = inverse(i(self.slope))?;
        for j in 0..3 {
            let d = if j == 0 {
                sub(base[j], offset)
            } else {
                base[j]
            };
            let h = (y[j] - dot(d, w)) * slope;
            base[j] = add(base[j], scale(coords(a.z()), h));
        }
        base[1] = scale(base[1], i(self.orientation));
        Some(base)
    }
}
