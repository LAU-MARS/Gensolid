//! Continue the first or last polynomial piece of a clamped spline.
//! The end knots move, but the parameter of every existing point stays
//! fixed. No small knot spans are inserted at the old boundary.

use super::{BCurve, BSurface};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Interval as I, Point3, Sign};

struct End {
    high: bool,
    limit: f64,
    degree: usize,
    // The same de Boor triangle applies to every row of the control net.
    factors: Vec<Vec<f64>>,
}

fn unsupported() -> Error {
    Error::unimplemented("spline continuation requires a local clamped end")
}

impl End {
    fn new(k: &[f64], degree: usize, high: bool, limit: f64) -> Result<Self> {
        let knot = |i: usize| if high { k[k.len() - 1 - i] } else { k[i] };
        let start = knot(degree);
        let x = I::point(limit) - I::point(start);
        let width = I::point(knot(degree + 1)) - I::point(start);
        // Extrapolation further than the adjacent span can amplify
        // control point errors arbitrarily. Never unwrap a periodic axis.
        if !limit.is_finite()
            || (knot(0) + 0.).to_bits() != (start + 0.).to_bits()
            || (x * width).sign() != Some(Sign::Negative)
            || (width.sqr() - x.sqr()).sign() != Some(Sign::Positive)
        {
            return Err(unsupported());
        }
        let mut factors = Vec::with_capacity(degree);
        for r in 1..=degree {
            let mut row = Vec::with_capacity(degree + 1 - r);
            for j in r..=degree {
                let a = (limit - knot(j)) / (knot(j + degree + 1 - r) - knot(j));
                if !a.is_finite() {
                    return Err(unsupported());
                }
                row.push(a);
            }
            factors.push(row);
        }
        Ok(Self {
            high,
            limit,
            degree,
            factors,
        })
    }

    fn move_knots(&self, k: &mut [f64]) {
        let first = if self.high {
            k.len() - self.degree - 1
        } else {
            0
        };
        k[first..=first + self.degree].fill(self.limit);
    }

    fn apply(
        &self,
        points: &mut [Point3],
        mut weights: Option<&mut [f64]>,
        stride: usize,
    ) -> Result<()> {
        let d = self.degree;
        let n = points.len();
        let index = |i: usize| {
            if self.high {
                n - 1 - i * stride
            } else {
                i * stride
            }
        };
        let mut work = (0..=d)
            .map(|i| {
                let j = index(i);
                (points[j], weights.as_ref().map_or(1., |w| w[j]))
            })
            .collect::<Vec<_>>();
        // Blossoming: the new pole d-r has r copies of the moved
        // endpoint followed by the original interior knot arguments.
        // It is exactly the last entry of row r. Evaluate the homogeneous
        // affine combinations relative to one pole for translation invariance.
        for (level, row) in self.factors.iter().enumerate() {
            for (j, &a) in row.iter().enumerate() {
                let (x, w) = work[j];
                let (y, z) = work[j + 1];
                let den = (z - w).mul_add(a, w);
                if !den.is_finite() || I::point(den).sign() != Some(Sign::Positive) {
                    return Err(Error::degenerate("nonpositive continued spline weight"));
                }
                work[j] = (x + (y - x) * (a * z / den), den);
            }
            let (q, w) = work[d - level - 1];
            let j = index(d - level - 1);
            points[j] = q;
            if let Some(out) = &mut weights {
                out[j] = w;
            }
        }
        Ok(())
    }
}

impl BCurve {
    /// Extend the clamped end adjacent to an out-of-domain parameter by
    /// continuing its rational polynomial. Refuses remote or periodic ends.
    pub fn continued(&self, limit: f64) -> Result<Self> {
        if self.periodic {
            return Err(unsupported());
        }
        let high = limit.total_cmp(&self.range().hi).is_gt();
        let end = End::new(&self.knots, self.degree, high, limit)?;
        let mut c = self.clone();
        end.apply(&mut c.points, c.weights.as_deref_mut(), 1)?;
        end.move_knots(&mut c.knots);
        Self::new(c.degree, c.knots, c.points, c.weights)
    }
}

impl BSurface {
    /// Continue one clamped boundary strip, preserving the original knot
    /// parameters and tensor-product basis along the other direction.
    pub fn continued(&self, along_u: bool, limit: f64, p: &Precision) -> Result<Self> {
        let (r, knots, d, count, stride) = if along_u {
            (
                self.ranges().0,
                &self.u_knots,
                self.u_degree,
                self.u_count,
                self.v_count,
            )
        } else {
            (
                self.ranges().1,
                &self.v_knots,
                self.v_degree,
                self.v_count,
                1,
            )
        };
        if r.periodic {
            return Err(unsupported());
        }
        let end = End::new(knots, d, limit.total_cmp(&r.hi).is_gt(), limit)?;
        let mut s = self.clone();
        for i in 0..self.points.len() / count {
            let start = if along_u { i } else { i * count };
            let row = start..=start + (count - 1) * stride;
            let weights = s.weights.as_mut().map(|w| &mut w[row.clone()]);
            end.apply(&mut s.points[row], weights, stride)?;
        }
        end.move_knots(if along_u {
            &mut s.u_knots
        } else {
            &mut s.v_knots
        });
        Self::new(
            s.u_degree, s.v_degree, s.u_knots, s.v_knots, s.u_count, s.v_count, s.points, s.weights,
        )?
        .with_periods(self.periodic.0, self.periodic.1, p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn knots() -> Vec<f64> {
        vec![0., 0., 0., 0., 0.25, 0.5, 0.5, 1., 1., 1., 1.]
    }

    #[test]
    fn rational_seam_accepts_common_scale_but_rejects_distortion() -> Result<()> {
        let p = Precision::DEFAULT;
        let make = |last| {
            BSurface::new(
                1,
                1,
                vec![0., 0., 1., 1.],
                vec![0., 0., 1., 1.],
                2,
                2,
                vec![
                    Point3::ORIGIN,
                    Point3::new(1., 0., 0.),
                    Point3::ORIGIN,
                    Point3::new(1., 0., 0.),
                ],
                Some(vec![1., 2., 4., last]),
            )
        };
        make(8.)?.with_periods(true, false, &p)?;
        assert!(make(4.)?.with_periods(true, false, &p).is_err());
        Ok(())
    }

    proptest! {
        #[test]
        fn moving_both_ends_preserves_the_rational_spline(
            shift in -8f64..8., size in 0.01f64..10., left in 0.001f64..0.2, right in 0.001f64..0.4
        ) {
            let p=Precision::DEFAULT;
            let pts=(0..7).map(|j|{
                let t=f64::from(j);
                Point3::new(shift+size*t.cos(),size*t,shift+t.sin())
            }).collect();
            let c=BCurve::new(3,knots(),pts,Some(vec![1.,1.1,1.,1.25,1.,1.1,1.]))?;
            let extended=c.continued(-left)?.continued(1.+right)?;
            for i in 0..=64 {
                let t=f64::from(i)/64.;
                let (a,b)=(c.eval(t),extended.eval(t));
                prop_assert!(a.point.distance(b.point)<p.solver());
                prop_assert!((a.d1-b.d1).length()<p.solver());
            }
        }
    }

    #[test]
    fn both_tensor_axes_match_their_boundary_polynomials() -> Result<()> {
        let p = Precision::DEFAULT;
        let mut pts = vec![];
        for u in [0., 0.5, 1.] {
            for v in [0., 1.] {
                pts.push(Point3::new(u, v, if u > 0.5 { v } else { 0. }));
            }
        }
        let s = BSurface::new(
            2,
            1,
            vec![0., 0., 0., 1., 1., 1.],
            vec![0., 0., 1., 1.],
            3,
            2,
            pts,
            None,
        )?;
        let t = s.continued(true, -0.25, &p)?.continued(false, 1.25, &p)?;
        for u in [-0.25, 0., 0.5, 1.] {
            for v in [0., 0.5, 1., 1.25] {
                assert!(t.eval(u, v).point.distance(Point3::new(u, v, u * u * v)) < p.solver());
            }
        }
        assert!(s.continued(true, -2., &p).is_err());
        assert!(s.continued(false, f64::INFINITY, &p).is_err());
        Ok(())
    }

    #[test]
    fn remote_periodic_and_nonpositive_weight_extensions_are_rejected() -> Result<()> {
        let p = Precision::DEFAULT;
        let c = BCurve::new(
            1,
            vec![0., 0., 1., 1.],
            vec![Point3::ORIGIN; 2],
            Some(vec![1., 4.]),
        )?;
        assert!(c.continued(-0.5).is_err());
        assert!(c.continued(3.).is_err());
        assert!(c.into_periodic(&p)?.continued(-0.125).is_err());
        Ok(())
    }
}
