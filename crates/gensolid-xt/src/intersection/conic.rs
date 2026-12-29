//! Finite plane cuts of a cone, including hyperbolic and parabolic arcs.
//! Project the unit circle of cone generators from the apex onto the plane
//! in homogeneous coordinates. This is a rational quadratic, without fitting.

use super::{dot, unsupported};
use gensolid_core::{Precision, Result};
use gensolid_geom::{BCurve, Cone, Curve, Plane};
use gensolid_math::{Frame, Interval, Point3, Vec3};

fn component(q: Point3, o: Point3, axis: Vec3) -> Interval {
    let k = Interval::point;
    (k(q.x) - k(o.x)) * k(axis.x) + (k(q.y) - k(o.y)) * k(axis.y) + (k(q.z) - k(o.z)) * k(axis.z)
}

fn apex(cone: &Cone) -> Point3 {
    let (r, angle) = cone.shape();
    cone.frame().origin() - cone.frame().z() * (r / angle.tan())
}

// Congruent, parallel double cones have identical quadratic terms. Their
// difference is the radical plane through the midpoint of the two apices.
// The final Bernstein check is against both original cones.
pub(super) fn parallel_cones(
    a: &Cone,
    b: &Cone,
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    let axis = a.frame().z();
    let angle = a.shape().1;
    if axis.cross(b.frame().z()).length() > p.angular() || (angle - b.shape().1).abs() > p.angular()
    {
        return Err(unsupported());
    }
    let delta = apex(b) - apex(a);
    let n = delta - axis * ((1. + angle.tan().powi(2)) * axis.dot(delta));
    let plane = Plane::new(Frame::from_axis(apex(a) + delta * 0.5, n, p)?);
    section(&plane, a, Some(b), limits, p)
}

pub(super) fn section(
    plane: &Plane,
    cone: &Cone,
    second: Option<&Cone>,
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    let origin = apex(cone);
    let axis = cone.frame().z();
    let slope = cone.shape().1.tan();
    let normal = plane.frame().z();
    let height = (plane.frame().origin() - origin).dot(normal);
    if height.abs() <= p.linear() {
        return Err(unsupported());
    }
    let radial = |point: Point3| {
        let d = point - origin;
        (d - axis * d.dot(axis))
            .normalized(p.linear())
            .ok_or_else(unsupported)
    };
    let x = radial(limits[0])?;
    let y = radial(limits[1])?;
    let z = (x + y).normalized(p.angular()).ok_or_else(unsupported)?;
    // The middle homogeneous control of the circular minor arc is
    // (unit bisector, cos(half angle)). Lift all three controls to rays.
    let rays = [
        axis + x * slope,
        axis * x.dot(z) + z * slope,
        axis + y * slope,
    ];
    let mut points = [origin; 3];
    let mut weights = [0.; 3];
    for (i, ray) in rays.into_iter().enumerate() {
        let sign = dot(ray, normal) * Interval::point(height.signum());
        if sign.lo() <= p.angular() {
            return Err(unsupported());
        }
        let den = ray.dot(normal);
        weights[i] = den.abs();
        points[i] = origin + ray * (height / den);
        let residual = component(points[i], plane.frame().origin(), normal);
        if !(points[i].is_finite() && residual.lo() >= -p.solver() && residual.hi() <= p.solver()) {
            return Err(unsupported());
        }
    }
    if points[0].distance(limits[0]) > p.linear() || points[2].distance(limits[1]) > p.linear() {
        return Err(unsupported());
    }
    certify(cone, &points, &weights, p)?;
    if let Some(b) = second {
        certify(b, &points, &weights, p)?;
    }
    Ok(Curve::BCurve(BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        points.into(),
        Some(weights.into()),
    )?))
}

// Bound the cone equation on the entire rational segment. Its homogeneous
// numerator X²+Y²-R² has degree four. Positive Bernstein bases and weights
// bound the absolute distance to the cone by max|coefficient|/(min W min R).
fn certify(cone: &Cone, points: &[Point3; 3], weights: &[f64; 3], p: &Precision) -> Result<()> {
    let f = cone.frame();
    let o = f.origin();
    let (radius, angle) = cone.shape();
    let k = Interval::point;
    let controls: [[Interval; 3]; 3] = std::array::from_fn(|i| {
        let q = points[i];
        let weight = k(weights[i]);
        [
            component(q, o, f.x()) * weight,
            component(q, o, f.y()) * weight,
            (k(radius) + component(q, o, f.z()) * k(angle.tan())) * weight,
        ]
    });
    let min_r = controls
        .iter()
        .map(|c| c[2].lo())
        .fold(f64::INFINITY, f64::min);
    let min_w = weights.iter().copied().fold(f64::INFINITY, f64::min);
    // Scale by three to avoid inward rounding of the central coefficient.
    let bound = (k(3.) * k(p.solver()) * k(min_r) * k(min_w)).lo();
    if !bound.is_finite() || bound <= 0. {
        return Err(unsupported());
    }
    let product = |i: usize, j: usize| {
        let (x, y) = (controls[i], controls[j]);
        x[0] * y[0] + x[1] * y[1] - x[2] * y[2]
    };
    let coefficients = [
        k(3.) * product(0, 0),
        k(3.) * product(0, 1),
        product(0, 2) + k(2.) * product(1, 1),
        k(3.) * product(1, 2),
        k(3.) * product(2, 2),
    ];
    if coefficients
        .iter()
        .any(|q| !(q.lo() >= -bound && q.hi() <= bound))
    {
        return Err(unsupported());
    }
    Ok(())
}
