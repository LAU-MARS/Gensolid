//! Non-uniform rational B-spline curves and surfaces.
//!
//! Evaluation follows Piegl & Tiller, *The NURBS Book* (2nd ed.): `find_span` is A2.1 and
//! `basis_derivatives` is A2.3; rational derivatives use the quotient rule on the
//! homogeneous form.

use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Point3, Vec3};

use crate::curve::CurveDerivs;
use crate::param::ParamRange;
use crate::surface::SurfaceDerivs;

mod continuation;

/// Index `i` of the knot span `[U_i, U_{i+1})` containing `u`, for `n + 1` control points
/// of degree `p`. `u` is clamped to the domain `[U_p, U_{n+1}]`.
pub(crate) fn find_span(n: usize, p: usize, u: f64, knots: &[f64]) -> usize {
    if u >= knots[n + 1] {
        // Last non-empty span, so the domain end evaluates like its interior.
        let mut span = n;
        while span > p && knots[span] >= knots[n + 1] {
            span -= 1;
        }
        return span;
    }
    if u <= knots[p] {
        let mut span = p;
        while span < n && knots[span + 1] <= knots[p] {
            span += 1;
        }
        return span;
    }
    let (mut low, mut high) = (p, n + 1);
    let mut mid = (low + high) / 2;
    while u < knots[mid] || u >= knots[mid + 1] {
        if u < knots[mid] {
            high = mid;
        } else {
            low = mid;
        }
        mid = (low + high) / 2;
    }
    mid
}

/// Non-zero basis functions and their derivatives up to order `n` at `u` in span `span`.
/// Row `k` holds the `k`-th derivatives of `N_{span-p..=span, p}`.
pub(crate) fn basis_derivatives(
    span: usize,
    u: f64,
    p: usize,
    n: usize,
    knots: &[f64],
) -> Vec<Vec<f64>> {
    let mut ndu = vec![vec![0.0; p + 1]; p + 1];
    let mut left = vec![0.0; p + 1];
    let mut right = vec![0.0; p + 1];
    ndu[0][0] = 1.0;
    for j in 1..=p {
        left[j] = u - knots[span + 1 - j];
        right[j] = knots[span + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            ndu[j][r] = right[r + 1] + left[j - r];
            let temp = ndu[r][j - 1] / ndu[j][r];
            ndu[r][j] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        ndu[j][j] = saved;
    }

    let mut ders = vec![vec![0.0; p + 1]; n + 1];
    for j in 0..=p {
        ders[0][j] = ndu[j][p];
    }
    let pi = p as isize;
    let mut a = [vec![0.0; p + 1], vec![0.0; p + 1]];
    for r in 0..=p {
        let ri = r as isize;
        let (mut s1, mut s2) = (0usize, 1usize);
        a[0][0] = 1.0;
        for k in 1..=n.min(p) {
            let ki = k as isize;
            let rk = ri - ki;
            let pk = (pi - ki) as usize;
            let mut d = 0.0;
            if rk >= 0 {
                let rk = rk as usize;
                a[s2][0] = a[s1][0] / ndu[pk + 1][rk];
                d = a[s2][0] * ndu[rk][pk];
            }
            let j1 = if rk >= -1 { 1 } else { (-rk) as usize };
            let j2 = if ri - 1 <= pi - ki { k - 1 } else { p - r };
            for j in j1..=j2 {
                let idx = (rk + j as isize) as usize;
                a[s2][j] = (a[s1][j] - a[s1][j - 1]) / ndu[pk + 1][idx];
                d += a[s2][j] * ndu[idx][pk];
            }
            if ri <= pi - ki {
                a[s2][k] = -a[s1][k - 1] / ndu[pk + 1][r];
                d += a[s2][k] * ndu[r][pk];
            }
            ders[k][r] = d;
            std::mem::swap(&mut s1, &mut s2);
        }
    }
    let mut factor = p as f64;
    for (k, row) in ders.iter_mut().enumerate().skip(1).take(n.min(p)) {
        for value in row {
            *value *= factor;
        }
        factor *= (p - k) as f64;
    }
    ders
}

fn validate_knots(degree: usize, count: usize, knots: &[f64], direction: &str) -> Result<()> {
    if degree == 0 {
        return Err(Error::invalid_argument(format!(
            "{direction} degree must be at least 1"
        )));
    }
    if count <= degree {
        return Err(Error::invalid_argument(format!(
            "{direction}: need at least degree + 1 control points"
        )));
    }
    if count.checked_add(degree).and_then(|n| n.checked_add(1)) != Some(knots.len()) {
        return Err(Error::invalid_argument(format!(
            "{direction}: knot count must equal control point count + degree + 1"
        )));
    }
    if knots.iter().any(|k| !k.is_finite()) || knots.windows(2).any(|w| w[0] > w[1]) {
        return Err(Error::invalid_argument(format!(
            "{direction}: knots must be finite and non-decreasing"
        )));
    }
    if knots[degree] >= knots[count] {
        return Err(Error::degenerate(format!(
            "{direction}: parameter domain is empty"
        )));
    }
    if !(knots[count] - knots[degree]).is_finite() {
        return Err(Error::invalid_argument(format!(
            "{direction}: parameter domain width must be finite"
        )));
    }
    // Knots are non-decreasing here, so `>=` means equal.
    if knots.windows(degree + 2).any(|w| w[0] >= w[degree + 1]) {
        return Err(Error::invalid_argument(format!(
            "{direction}: knot multiplicity exceeds degree + 1"
        )));
    }
    Ok(())
}

fn validate_points_and_weights(points: &[Point3], weights: Option<&[f64]>) -> Result<()> {
    if points.iter().any(|p| !p.is_finite()) {
        return Err(Error::invalid_argument("control points must be finite"));
    }
    if let Some(weights) = weights {
        if weights.len() != points.len() {
            return Err(Error::invalid_argument(
                "weight count must equal control point count",
            ));
        }
        if weights.iter().any(|w| !(w.is_finite() && *w > 0.0)) {
            return Err(Error::invalid_argument(
                "weights must be finite and positive",
            ));
        }
    }
    Ok(())
}

/// NURBS curve. Polynomial when `weights` is `None`.
#[derive(Clone, Debug, PartialEq)]
pub struct BCurve {
    periodic: bool,
    degree: usize,
    knots: Vec<f64>,
    points: Vec<Point3>,
    weights: Option<Vec<f64>>,
}

impl BCurve {
    /// Creates a curve after validating degree, knots, points and weights.
    pub fn new(
        degree: usize,
        knots: Vec<f64>,
        points: Vec<Point3>,
        weights: Option<Vec<f64>>,
    ) -> Result<Self> {
        validate_knots(degree, points.len(), &knots, "curve")?;
        validate_points_and_weights(&points, weights.as_deref())?;
        Ok(Self {
            periodic: false,
            degree,
            knots,
            points,
            weights,
        })
    }

    /// Degree.
    pub const fn degree(&self) -> usize {
        self.degree
    }

    /// Knot vector.
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    /// Control points.
    pub fn points(&self) -> &[Point3] {
        &self.points
    }

    /// Weights, if rational.
    pub fn weights(&self) -> Option<&[f64]> {
        self.weights.as_deref()
    }

    /// Parameter domain `[U_p, U_{n+1}]`.
    pub fn range(&self) -> ParamRange {
        ParamRange {
            lo: self.knots[self.degree],
            hi: self.knots[self.points.len()],
            periodic: self.periodic,
        }
    }

    /// Repeat a supplied complete period without changing its knots or poles.
    /// Only position continuity at the join is required. Multiple knots may
    /// encode a crease, so derivatives at the join use the right-hand span.
    pub fn into_periodic(mut self, precision: &Precision) -> Result<Self> {
        let domain = self.range();
        let left = self.eval(domain.lo).point;
        let right = self.eval(domain.hi).point;
        if !left.is_finite() || !right.is_finite() || left.distance(right) > precision.linear() {
            return Err(Error::invalid_argument(
                "periodic curve endpoints do not coincide",
            ));
        }
        self.periodic = true;
        Ok(self)
    }

    /// Reverse the geometry while retaining the numerical parameter domain.
    pub fn reversed(&self) -> Result<Self> {
        let r = self.range();
        let mut reversed = Self::new(
            self.degree,
            self.knots.iter().rev().map(|t| r.lo + (r.hi - t)).collect(),
            self.points.iter().rev().copied().collect(),
            self.weights
                .as_ref()
                .map(|w| w.iter().rev().copied().collect()),
        )?;
        reversed.periodic = self.periodic;
        Ok(reversed)
    }

    /// Point and first derivative at `t` (wrapped for periodic curves, otherwise clamped).
    pub fn eval(&self, t: f64) -> CurveDerivs {
        self.eval_in_domain(self.range().normalize(t))
    }

    /// Upper one-sided limit before periodic reduction.
    pub(crate) fn upper_limit(&self) -> CurveDerivs {
        self.eval_in_domain(self.range().hi)
    }

    fn eval_in_domain(&self, t: f64) -> CurveDerivs {
        let p = self.degree;
        let n = self.points.len() - 1;
        let span = find_span(n, p, t, &self.knots);
        let ders = basis_derivatives(span, t, p, 1, &self.knots);
        // Rational geometry is invariant under a common weight scale. Normalising
        // the active weights prevents harmless common scales from overflowing the
        // homogeneous coordinates (or underflowing their denominator).
        let weight_scale = self.weights.as_ref().map_or(1.0, |weights| {
            weights[span - p..=span].iter().copied().fold(0.0, f64::max)
        });
        // Evaluate relative to an active control point. This avoids subtracting
        // large translated homogeneous coordinates in the quotient derivative.
        // At the clamped upper limit the last pole has the only nonzero
        // value coefficient. Using it as the origin preserves that pole
        // exactly, even when the other coordinates are much larger.
        // A one-ulp excursion here can put a UV endpoint off its patch.
        let reference = if t >= self.knots[n + 1] && self.knots[n + p + 1] <= self.knots[n + 1] {
            self.points[n]
        } else {
            self.points[span - p]
        };
        let (mut a, mut da) = (Vec3::ZERO, Vec3::ZERO);
        let (mut w, mut dw) = (0.0, 0.0);
        for (k, (&n0, &n1)) in ders[0].iter().zip(&ders[1]).enumerate() {
            let i = span - p + k;
            let wi = self.weights.as_ref().map_or(1.0, |ws| ws[i] / weight_scale);
            let pi = (self.points[i] - reference) * wi;
            a += pi * n0;
            da += pi * n1;
            w += wi * n0;
            dw += wi * n1;
        }
        let c = a / w;
        CurveDerivs {
            point: reference + c,
            d1: (da - c * dw) / w,
        }
    }
}

/// NURBS surface. Control points are stored row-major: index `i * v_count + j` where `i`
/// runs along `u` and `j` along `v`.
#[derive(Clone, Debug, PartialEq)]
pub struct BSurface {
    periodic: (bool, bool),
    u_degree: usize,
    v_degree: usize,
    u_knots: Vec<f64>,
    v_knots: Vec<f64>,
    u_count: usize,
    v_count: usize,
    points: Vec<Point3>,
    weights: Option<Vec<f64>>,
}

impl BSurface {
    /// Creates a surface after validating degrees, knots, points and weights.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        u_degree: usize,
        v_degree: usize,
        u_knots: Vec<f64>,
        v_knots: Vec<f64>,
        u_count: usize,
        v_count: usize,
        points: Vec<Point3>,
        weights: Option<Vec<f64>>,
    ) -> Result<Self> {
        if u_count.checked_mul(v_count) != Some(points.len()) {
            return Err(Error::invalid_argument(
                "control net size must equal u_count * v_count",
            ));
        }
        validate_knots(u_degree, u_count, &u_knots, "u")?;
        validate_knots(v_degree, v_count, &v_knots, "v")?;
        validate_points_and_weights(&points, weights.as_deref())?;
        Ok(Self {
            periodic: (false, false),
            u_degree,
            v_degree,
            u_knots,
            v_knots,
            u_count,
            v_count,
            points,
            weights,
        })
    }

    /// Degrees in `u` and `v`.
    pub const fn degrees(&self) -> (usize, usize) {
        (self.u_degree, self.v_degree)
    }

    /// Control net dimensions in `u` and `v`.
    pub const fn counts(&self) -> (usize, usize) {
        (self.u_count, self.v_count)
    }

    /// Knot vectors in the `u` and `v` directions.
    pub fn knots(&self) -> (&[f64], &[f64]) {
        (&self.u_knots, &self.v_knots)
    }

    /// Row-major control points.
    pub fn points(&self) -> &[Point3] {
        &self.points
    }

    /// Row-major weights, if rational.
    pub fn weights(&self) -> Option<&[f64]> {
        self.weights.as_deref()
    }

    /// Parameter domains in `u` and `v`.
    pub fn ranges(&self) -> (ParamRange, ParamRange) {
        (
            ParamRange {
                lo: self.u_knots[self.u_degree],
                hi: self.u_knots[self.u_count],
                periodic: self.periodic.0,
            },
            ParamRange {
                lo: self.v_knots[self.v_degree],
                hi: self.v_knots[self.v_count],
                periodic: self.periodic.1,
            },
        )
    }

    /// Mark complete periodic axes after checking their whole boundary
    /// curves. Bound the change of rational basis as well as the pole gap.
    pub fn with_periods(mut self, u: bool, v: bool, p: &Precision) -> Result<Self> {
        let (ur, vr) = self.ranges();
        for (wrap, axis, range) in [(u, true, ur), (v, false, vr)] {
            if !wrap {
                continue;
            }
            let a = self.iso_curve(axis, range.lo)?;
            let b = self.iso_curve(axis, range.hi)?;
            if !matching_seam(&a, &b, p)? {
                return Err(Error::unimplemented(
                    "periodic surface lacks a verified matching seam",
                ));
            }
        }
        self.periodic = (u, v);
        Ok(self)
    }

    /// Exact rational isoparametric curve. `constant_u` selects a fixed U value.
    pub fn iso_curve(&self, constant_u: bool, parameter: f64) -> Result<BCurve> {
        let (range, degree, count, knots) = if constant_u {
            (self.ranges().0, self.u_degree, self.u_count, &self.u_knots)
        } else {
            (self.ranges().1, self.v_degree, self.v_count, &self.v_knots)
        };
        let parameter = if range.periodic {
            range.normalize(parameter)
        } else {
            parameter
        };
        if !parameter.is_finite() || parameter < range.lo || parameter > range.hi {
            return Err(Error::invalid_argument(
                "isoparameter outside surface domain",
            ));
        }
        let span = find_span(count - 1, degree, parameter, knots);
        let basis = basis_derivatives(span, parameter, degree, 0, knots);
        let other_count = if constant_u {
            self.v_count
        } else {
            self.u_count
        };
        let mut points = Vec::with_capacity(other_count);
        let mut weights = Vec::with_capacity(other_count);
        for k in 0..other_count {
            let mut h = [0.0; 4];
            for (j, &basis_value) in basis[0].iter().enumerate() {
                let i = span - degree + j;
                let index = if constant_u {
                    i * self.v_count + k
                } else {
                    k * self.v_count + i
                };
                let w = self.weights.as_ref().map_or(1.0, |w| w[index]) * basis_value;
                let p = self.points[index];
                for (a, b) in h.iter_mut().zip([p.x, p.y, p.z, 1.0]) {
                    *a += b * w;
                }
            }
            if !h[3].is_finite() || h[3] <= 0.0 {
                return Err(Error::degenerate("invalid homogeneous isocurve weight"));
            }
            points.push(Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]));
            weights.push(h[3]);
        }
        let (degree, knots) = if constant_u {
            (self.v_degree, self.v_knots.clone())
        } else {
            (self.u_degree, self.u_knots.clone())
        };
        let mut curve = BCurve::new(degree, knots, points, Some(weights))?;
        curve.periodic = if constant_u {
            self.periodic.1
        } else {
            self.periodic.0
        };
        Ok(curve)
    }

    /// Point and first partial derivatives, wrapping each periodic parameter.
    pub fn eval(&self, u: f64, v: f64) -> SurfaceDerivs {
        let (ur, vr) = self.ranges();
        let (u, v) = (ur.normalize(u), vr.normalize(v));
        let (pu, pv) = (self.u_degree, self.v_degree);
        let su = find_span(self.u_count - 1, pu, u, &self.u_knots);
        let sv = find_span(self.v_count - 1, pv, v, &self.v_knots);
        let nu = basis_derivatives(su, u, pu, 1, &self.u_knots);
        let nv = basis_derivatives(sv, v, pv, 1, &self.v_knots);
        let mut weight_scale: f64 = 1.0;
        if let Some(weights) = &self.weights {
            weight_scale = 0.0;
            for i in su - pu..=su {
                for j in sv - pv..=sv {
                    weight_scale = weight_scale.max(weights[i * self.v_count + j]);
                }
            }
        }
        let reference = self.points[(su - pu) * self.v_count + sv - pv];
        let (mut a, mut au, mut av) = (Vec3::ZERO, Vec3::ZERO, Vec3::ZERO);
        let (mut w, mut wu, mut wv) = (0.0, 0.0, 0.0);
        for (k, (&u0, &u1)) in nu[0].iter().zip(&nu[1]).enumerate() {
            for (l, (&v0, &v1)) in nv[0].iter().zip(&nv[1]).enumerate() {
                let idx = (su - pu + k) * self.v_count + (sv - pv + l);
                let wi = self
                    .weights
                    .as_ref()
                    .map_or(1.0, |ws| ws[idx] / weight_scale);
                let pw = (self.points[idx] - reference) * wi;
                let (b, bu, bv) = (u0 * v0, u1 * v0, u0 * v1);
                a += pw * b;
                au += pw * bu;
                av += pw * bv;
                w += wi * b;
                wu += wi * bu;
                wv += wi * bv;
            }
        }
        let s = a / w;
        SurfaceDerivs {
            point: reference + s,
            du: (au - s * wu) / w,
            dv: (av - s * wv) / w,
        }
    }
}

// With identical knot bases the normalized coefficients on side B are
// those on A multiplied by r_i / mean(r), r_i = wBi / wAi. Their total
// absolute change is bounded by (max r - min r) / min r. Translate by
// one pole before applying the triangle inequality. A common rescaling
// of the weights therefore costs only the interval rounding allowance.
fn matching_seam(a: &BCurve, b: &BCurve, p: &Precision) -> Result<bool> {
    use gensolid_math::{Interval as I, Sign};
    let distance = |x: Point3, y: Point3| {
        let d = [(x.x, y.x), (x.y, y.y), (x.z, y.z)]
            .into_iter()
            .fold(I::point(0.), |d, (x, y)| {
                d + (I::point(x) - I::point(y)).sqr()
            });
        d.hi().sqrt().next_up()
    };
    let mut gap = 0f64;
    let mut radius = 0f64;
    for (&x, &y) in a.points().iter().zip(b.points()) {
        gap = gap.max(distance(x, y));
        radius = radius.max(distance(y, b.points()[0]));
    }
    let mut cost = I::point(gap);
    if let (Some(x), Some(y)) = (a.weights(), b.weights())
        && x != y
    {
        let mut ratios = crate::nurbs_bounds::divide(I::point(y[0]), I::point(x[0]))?;
        for (&w, &v) in x.iter().zip(y) {
            ratios = ratios.hull(crate::nurbs_bounds::divide(I::point(v), I::point(w))?);
        }
        if ratios.sign() != Some(Sign::Positive) {
            return Ok(false);
        }
        cost = cost
            + I::point(radius)
                * crate::nurbs_bounds::divide(I::point(ratios.width()), I::point(ratios.lo()))?;
    }
    Ok((I::point(p.linear()) - cost).sign() == Some(Sign::Positive))
}

#[cfg(test)]
mod tests {
    use std::f64::consts::FRAC_1_SQRT_2;

    use gensolid_core::Precision;
    use proptest::prelude::*;

    use super::*;

    /// Quarter circle of radius 1 as a rational quadratic.
    fn quarter_circle() -> BCurve {
        BCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
        )
        .unwrap()
    }

    #[test]
    fn rejects_bad_knot_vectors() {
        let pts = vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)];
        assert!(BCurve::new(1, vec![0.0, 0.0, 1.0], pts.clone(), None).is_err());
        assert!(BCurve::new(1, vec![0.0, 1.0, 0.5, 1.0], pts.clone(), None).is_err());
        assert!(BCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], pts, None).is_ok());
    }

    #[test]
    fn linear_bcurve_matches_segment() {
        let c = BCurve::new(
            1,
            vec![0.0, 0.0, 2.0, 2.0],
            vec![Point3::ORIGIN, Point3::new(4.0, 2.0, 0.0)],
            None,
        )
        .unwrap();
        let d = c.eval(0.5);
        assert_eq!(d.point, Point3::new(1.0, 0.5, 0.0));
        assert_eq!(d.d1, Vec3::new(2.0, 1.0, 0.0));
    }

    proptest! {
        #[test]
        fn rational_quarter_circle_is_exact(t in 0.0f64..=1.0) {
            let tol = Precision::DEFAULT.linear();
            let d = quarter_circle().eval(t);
            prop_assert!((d.point.to_vec().length() - 1.0).abs() <= tol);
            // The tangent of a circle is perpendicular to its radius.
            prop_assert!(d.point.to_vec().dot(d.d1).abs() <= tol * d.d1.length());
        }

        #[test]
        fn curve_derivative_matches_finite_difference(t in 0.05f64..0.95) {
            let c = BCurve::new(
                3,
                vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0],
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 2.0, 0.0),
                    Point3::new(2.0, -1.0, 1.0),
                    Point3::new(3.0, 1.0, 2.0),
                    Point3::new(4.0, 0.0, 0.0),
                ],
                Some(vec![1.0, 2.0, 0.5, 1.5, 1.0]),
            )
            .unwrap();
            let h = Precision::DEFAULT.linear().sqrt();
            let fd = (c.eval(t + h).point - c.eval(t - h).point) / (2.0 * h);
            let d1 = c.eval(t).d1;
            prop_assert!((fd - d1).length() <= h * (1.0 + d1.length()));
        }
    }

    #[test]
    fn inserting_knots_copies_unaffected_control_points_exactly() -> Result<()> {
        let q = Precision::DEFAULT.solver();
        let last = Point3::new(q, q, q);
        let poles = vec![
            Point3::new(2., 1., 0.),
            Point3::new(1., 2., 1.),
            Point3::ORIGIN,
            last,
        ];
        for weights in [None, Some(vec![3., 1., 2., 1.])] {
            let c = BCurve::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.], poles.clone(), weights)?;
            let refined = c.insert_knots(&[0.25, 0.25, 0.25])?;
            assert_eq!(refined.points()[0], poles[0]);
            assert_eq!(&refined.points()[5..], &poles[2..]);
            assert_eq!(c.trim([0.25, 1.])?.points().last(), Some(&last));
        }
        Ok(())
    }

    #[test]
    fn clamped_curve_retains_small_upper_endpoint() -> Result<()> {
        let p = Precision::DEFAULT;
        let start = Point3::new(1., -1., 0.);
        let end = Point3::new(p.solver(), -p.solver(), 0.);
        for weights in [None, Some(vec![3., 2.])] {
            let c = BCurve::new(1, vec![0., 0., 1., 1.], vec![start, end], weights)?;
            assert_eq!(c.eval(1.).point, end);
            assert_eq!(c.eval(0.).point, start);
            assert_eq!(c.reversed()?.eval(0.).point, end);
        }
        Ok(())
    }

    #[test]
    fn bilinear_surface_eval() {
        let s = BSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            2,
            2,
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 1.0),
            ],
            None,
        )
        .unwrap();
        let d = s.eval(0.5, 0.5);
        assert_eq!(d.point, Point3::new(0.5, 0.5, 0.25));
        assert_eq!(d.du, Vec3::new(1.0, 0.0, 0.5));
        assert_eq!(d.dv, Vec3::new(0.0, 1.0, 0.5));
    }
}
