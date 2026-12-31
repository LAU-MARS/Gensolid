//! Finite plane cuts of cylinders and cones, including hyperbolic and parabolic arcs.
//! Project the unit circle of cone generators from the apex onto the plane
//! in homogeneous coordinates. This is a rational quadratic, without fitting.

use super::{dot, unsupported};
use gensolid_core::{Precision, Result};
use gensolid_geom::{BCurve, Cone, Curve, Cylinder, Plane};
use gensolid_math::{Frame, Interval, Point3, Sign, Vec3};

#[cfg(test)]
mod finite_tests;

fn component(q: Point3, o: Point3, axis: Vec3) -> Interval {
    let k = Interval::point;
    (k(q.x) - k(o.x)) * k(axis.x) + (k(q.y) - k(o.y)) * k(axis.y) + (k(q.z) - k(o.z)) * k(axis.z)
}

fn apex(cone: &Cone) -> Point3 {
    let (r, angle) = cone.shape();
    cone.frame().origin() - cone.frame().z() * (r / angle.tan())
}

/// For a nearly axial cut the complete ellipse may exceed the size box.
/// Solve at the two finite axial coordinates and lift a rational circular
/// minor arc along generators. Never construct the distant ellipse centre.
pub(super) fn cylinder_arc(
    plane: &Plane,
    cylinder: &Cylinder,
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    let f = cylinder.frame();
    let (o, axis, r) = (f.origin(), f.z(), cylinder.radius());
    let (q, n) = (plane.frame().origin(), plane.frame().z());
    let k = Interval::point;
    let d = dot(axis, n);
    if (d.sqr() - k(p.angular()).sqr()).sign() != Some(Sign::Positive)
        || (k(r).sqr() - d.sqr() * k(p.size()).sqr()).sign() != Some(Sign::Positive)
    {
        return Err(unsupported());
    }
    let den = axis.dot(n);
    let x = (n - axis * den)
        .normalized(p.angular())
        .ok_or_else(unsupported)?;
    let y = axis.cross(x);
    let height = (q - o).dot(n);
    let end = |tip: Point3| -> Result<(Vec3, f64)> {
        let t = (tip - o).dot(axis);
        let u = (height - t * den) / x.dot(n);
        if (k(r).sqr() - k(u).sqr()).sign() != Some(Sign::Positive) {
            return Err(unsupported());
        }
        let side = match component(tip, o, y).sign() {
            Some(Sign::Positive) => 1.,
            Some(Sign::Negative) => -1.,
            _ => return Err(unsupported()),
        };
        let radial = x * u + y * (side * (r * r - u * u).sqrt());
        if (o + radial + axis * t).distance(tip) > p.linear() {
            return Err(unsupported());
        }
        Ok((radial, t))
    };
    let (a, s) = end(limits[0])?;
    let (b, t) = end(limits[1])?;
    let w = (a + b).length() / (2. * r);
    if !w.is_finite() || (k(w) - k(p.angular())).sign() != Some(Sign::Positive) {
        return Err(unsupported());
    }
    // The middle pole is the chord midpoint divided by cos²(half-angle)
    // in the radial plane. Lift just its displacement from the chord.
    // Computing sin² from the chord avoids cancellation before dividing
    // by n.axis, which can be only marginally above angular precision.
    let mid = (a + b) * (0.5 / (w * w));
    let sin2 = (a - b).length_squared() / (4. * r * r);
    let h = (s + t) * 0.5 - mid.dot(n) * sin2 / den;
    let points = [o + a + axis * s, o + mid + axis * h, o + b + axis * t];
    let weights = [1., w, 1.];
    // Exclude axial turning points. The derivative numerator of a
    // positive rational quadratic is a positive combination of pairwise
    // control differences, so strict axial order proves injectivity.
    let order = component(points[2], points[0], axis).sign();
    let side = component(points[0], o, y).sign();
    if !matches!(order, Some(Sign::Positive | Sign::Negative))
        || !matches!(side, Some(Sign::Positive | Sign::Negative))
        || component(points[1], points[0], axis).sign() != order
        || component(points[2], points[1], axis).sign() != order
    {
        return Err(unsupported());
    }
    // Positive weights put the whole segment inside the control hull.
    for point in points {
        let residual = component(point, q, n);
        if !point.is_finite()
            || component(point, o, y).sign() != side
            || [point.x, point.y, point.z]
                .iter()
                .any(|a| a.abs() > p.size() * 0.5)
            || !(residual.lo() >= -p.solver() && residual.hi() <= p.solver())
        {
            return Err(unsupported());
        }
    }
    certify_profile(f, r, 0., &points, &weights, p)?;
    Ok(Curve::BCurve(BCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        points.into(),
        Some(weights.into()),
    )?))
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

fn certify(cone: &Cone, points: &[Point3; 3], weights: &[f64; 3], p: &Precision) -> Result<()> {
    let (radius, angle) = cone.shape();
    certify_profile(cone.frame(), radius, angle.tan(), points, weights, p)
}

// Bound the cylinder or cone equation on the entire rational segment.
// Its homogeneous numerator X²+Y²-R² has degree four. Positive Bernstein
// bases and weights bound radial error by max|coefficient|/(min W min R).
fn certify_profile(
    f: &Frame,
    radius: f64,
    slope: f64,
    points: &[Point3; 3],
    weights: &[f64; 3],
    p: &Precision,
) -> Result<()> {
    let o = f.origin();
    let k = Interval::point;
    let controls: [[Interval; 3]; 3] = std::array::from_fn(|i| {
        let q = points[i];
        let weight = k(weights[i]);
        [
            component(q, o, f.x()) * weight,
            component(q, o, f.y()) * weight,
            (k(radius) + component(q, o, f.z()) * k(slope)) * weight,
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
