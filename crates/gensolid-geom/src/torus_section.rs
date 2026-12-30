//! Regular closed components of a plane cut of a ring or spindle torus.
//!
//! Take Z along the torus axis, X along the projection of the plane
//! normal, Y = Z × X. At tube angle v, the torus requires
//! ρ = R + r cos v, z = r sin v. The plane h x + q z = d then fixes
//! x, leaving just two roots y = ±sqrt((ρ - x)(ρ + x)).

mod equal_tube;
mod twin;

use crate::{CurveDerivs, ParamRange, Plane, Torus};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Interval, Point3, Sign, Vec3};
use std::f64::consts::TAU;

/// An oriented plane/torus section, possibly bounded by tangent limits.
#[derive(Clone, Debug, PartialEq)]
pub struct TorusSection {
    torus: Torus,
    x_axis: Vec3,
    y_axis: Vec3,
    height: f64,
    horizontal: f64,
    axial: f64,
    component: Component,
    orientation: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Component {
    EqualTube(equal_tube::Arm),
    Twin {
        range: ParamRange,
        side: f64,
    },
    Band {
        mid: f64,
        half: f64,
        sides: [f64; 2],
    },
    Pinched {
        side: f64,
        start: f64,
        scale: f64,
        range: ParamRange,
    },
    Separate {
        root: f64,
    },
    Oval {
        sign: f64,
        phase: f64,
        stretch: f64,
        span: f64,
    },
}

fn components(v: Vec3) -> [Interval; 3] {
    [v.x, v.y, v.z].map(Interval::point)
}

fn dot(a: [Interval; 3], b: [Interval; 3]) -> Interval {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn delta(point: Point3, origin: Point3) -> [Interval; 3] {
    let a = components(point - Point3::ORIGIN);
    let b = components(origin - Point3::ORIGIN);
    std::array::from_fn(|i| a[i] - b[i])
}

fn sqrt_interval(q: Interval) -> Interval {
    Interval::new(q.lo().sqrt().next_down(), q.hi().sqrt().next_up()).unwrap_or(Interval::ENTIRE)
}

impl TorusSection {
    /// A regular plane section on the nonnegative-radius spindle sheet.
    /// Both hρ ± (d - qz) must stay positive between the two turns.
    pub fn spindle(
        plane: Plane,
        spindle: crate::Spindle,
        seed: Point3,
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        let bad = || Error::unimplemented("unresolved plane/spindle component");
        let torus = spindle.meridian;
        let (major, minor) = torus.radii();
        let origin = torus.frame().origin();
        let axis = torus.frame().z();
        let normal = plane.frame().z();
        let y_axis = axis.cross(normal).normalized(p.angular()).ok_or_else(bad)?;
        let x_axis = y_axis.cross(axis).normalized(p.angular()).ok_or_else(bad)?;
        let horizontal = x_axis.dot(normal);
        let axial = axis.dot(normal);
        let height = (plane.frame().origin() - origin).dot(normal);
        let q = torus.frame().to_local(seed);
        let v = q.z.atan2(q.x.hypot(q.y) - major);
        let amplitude = minor * horizontal.hypot(axial);
        let phase = axial.atan2(horizontal);
        let range = spindle.meridian_range();
        let (mut lo, mut hi) = (range.lo, range.hi);
        let mut sides = [0.; 2];
        let i = Interval::point;
        let positive = |x: Interval| (x - i(p.linear())).sign() == Some(Sign::Positive);
        // Each factor is hR - side*d + A cos(v - side*phase).
        // Intersect the positive lobes containing the witness. A contact
        // at a pole has two vanishing factors and is not a regular turn.
        for side in [-1., 1.] {
            let c = i(horizontal) * i(major) - i(side) * i(height);
            if positive(c - i(amplitude)) {
                continue;
            }
            if !positive(c + i(amplitude)) || !positive(i(amplitude) - c) {
                return Err(bad());
            }
            let width = ((side * height - horizontal * major) / amplitude).acos();
            let center = side * phase + TAU * ((v - side * phase) / TAU).round();
            let (a, b) = (center - width, center + width);
            if (i(a) - i(lo)).sign() == Some(Sign::Positive) {
                lo = a;
                sides[0] = side;
            }
            if (i(hi) - i(b)).sign() == Some(Sign::Positive) {
                hi = b;
                sides[1] = side;
            }
        }
        if (i(hi) - i(lo) - i(p.angular())).sign() != Some(Sign::Positive)
            || sides.iter().any(|&side| i(side).sign() == Some(Sign::Zero))
            || [lo, hi]
                .into_iter()
                .any(|w| !positive(i(major) + i(minor) * i(w.cos())))
        {
            return Err(bad());
        }
        let section = Self {
            torus,
            x_axis,
            y_axis,
            height,
            horizontal,
            axial,
            component: Component::Band {
                mid: lo.midpoint(hi),
                half: (hi - lo) * 0.5,
                sides,
            },
            orientation: if reverse { -1. } else { 1. },
        };
        let check = section.eval(section.parameter(seed));
        if !seed.is_finite()
            || !check.point.is_finite()
            || !check.d1.is_finite()
            || check.point.distance(seed) > p.linear()
        {
            return Err(bad());
        }
        Ok(section)
    }

    // v = mid + half sin(t). At the nearer turn w, divide out cos²(t)
    // analytically using cos(v)-cos(w) and 1-|sin(t)|=cos²(t)/(1+|sin(t)|).
    // This leaves a finite positive y/cos(t) even at a turning point.
    fn band_scale(&self, sine: f64, mid: f64, half: f64, sides: [f64; 2]) -> f64 {
        let upper = sine.is_sign_positive();
        let side = sides[usize::from(upper)];
        let direction = if upper { 1. } else { -1. };
        let end = mid + direction * half;
        let v = mid + half * sine;
        let (r, tube) = self.torus.radii();
        let phase = side * self.axial.atan2(self.horizontal);
        let amplitude = tube * self.horizontal.hypot(self.axial);
        let gap = half * (1. - sine.abs()) * 0.5;
        let sinc = if gap.to_bits() == 0 {
            1.
        } else {
            gap.sin() / gap
        };
        let divided = direction * amplitude * (v.midpoint(end) - phase).sin() * sinc * half
            / (1. + sine.abs());
        let other = self.horizontal * (r + tube * v.cos())
            + side * (self.height - self.axial * tube * v.sin());
        (divided * other).sqrt() / self.horizontal
    }
    /// Touching branches have distinct one-sided tangents at the pinch.
    pub fn range(&self) -> ParamRange {
        match self.component {
            Component::EqualTube(_) => equal_tube::Arm::RANGE,
            Component::Pinched { range, .. } | Component::Twin { range, .. } => range,
            _ => ParamRange::FULL_TURN,
        }
    }

    /// A directed arc on a plane tangent to the inside of a ring torus.
    /// The double root must agree to solver precision, and the other
    /// factor must remain positive throughout the entire tube turn.
    pub fn terminated(
        plane: Plane,
        torus: Torus,
        seed: Point3,
        limits: [Point3; 2],
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        let bad = || Error::unimplemented("unsupported plane/torus termination");
        let axis = torus.frame().z();
        let normal = plane.frame().z();
        let origin = torus.frame().origin();
        let (major, minor) = torus.radii();
        let y_axis = axis.cross(normal).normalized(p.angular()).ok_or_else(bad)?;
        let x_axis = y_axis.cross(axis).normalized(p.angular()).ok_or_else(bad)?;
        let horizontal = normal.dot(x_axis);
        let axial = normal.dot(axis);
        let height = (plane.frame().origin() - origin).dot(normal);
        let amplitude = minor * horizontal.hypot(axial);
        let i = Interval::point;
        let signed = |x: Interval| match x.sign() {
            Some(Sign::Positive) => Ok(1.),
            Some(Sign::Negative) => Ok(-1.),
            _ => Err(bad()),
        };
        let side = signed(dot(
            delta(plane.frame().origin(), origin),
            components(normal),
        ))?;
        let root = signed(dot(delta(seed, origin), components(y_axis)))?;
        let center = i(horizontal) * i(major) - i(amplitude);
        let offset = i(side) * i(height);
        let gap = center - offset;
        let budget = i(p.solver().min(major * p.angular())) * i(horizontal);
        if (budget - gap).sign() != Some(Sign::Positive)
            || (budget + gap).sign() != Some(Sign::Positive)
            || (center + offset - i(p.linear())).sign() != Some(Sign::Positive)
        {
            return Err(bad());
        }
        let orientation = if reverse { -root } else { root };
        let start = (side * axial).atan2(horizontal) + std::f64::consts::PI;
        let scale = (2. * amplitude).sqrt() * root * orientation / horizontal;
        let component = |lo, hi| Component::Pinched {
            side,
            start,
            scale,
            range: ParamRange::bounded(lo, hi),
        };
        let mut section = Self {
            torus,
            x_axis,
            y_axis,
            height,
            horizontal,
            axial,
            orientation,
            component: component(0., TAU),
        };
        let tip = section.eval(0.).point;
        let lo = if tip.distance(limits[0]) <= p.linear() {
            0.
        } else {
            section.parameter(limits[0])
        };
        let hi = if tip.distance(limits[1]) <= p.linear() {
            TAU
        } else {
            section.parameter(limits[1])
        };
        if !tip.is_finite()
            || seed.distance(tip) <= p.linear()
            || (i(hi) - i(lo) - i(p.angular())).sign() != Some(Sign::Positive)
        {
            return Err(bad());
        }
        section.component = component(lo, hi);
        for (t, q) in [
            (section.parameter(seed), seed),
            (lo, limits[0]),
            (hi, limits[1]),
        ] {
            let d = section.eval(t);
            if !q.is_finite()
                || !d.point.is_finite()
                || !d.d1.is_finite()
                || q.distance(d.point) > p.linear()
            {
                return Err(bad());
            }
        }
        Ok(section)
    }
    /// Choose the branch containing `seed`. The tangent follows the plane
    /// normal crossed with the torus normal, unless `reverse` is set.
    /// Reject touching roots, incomplete tube-angle domains and off-curve seeds.
    pub fn new(
        plane: Plane,
        torus: Torus,
        seed: Point3,
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        Self::construct(plane, torus, seed, reverse, false, p)
    }

    /// Construct a single regular oval where the plane crosses only one
    /// side of the ring. The two roots join smoothly at the ends of the
    /// admissible tube-angle interval. Tangent cuts remain unsupported.
    pub fn oval(
        plane: Plane,
        torus: Torus,
        seed: Point3,
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        Self::construct(plane, torus, seed, reverse, true, p)
    }

    fn construct(
        plane: Plane,
        torus: Torus,
        seed: Point3,
        reverse: bool,
        oval: bool,
        p: &Precision,
    ) -> Result<Self> {
        let ambiguous =
            || Error::unimplemented("plane/torus cut lacks the requested regular component");
        if !seed.is_finite() {
            return Err(Error::invalid_argument(
                "non-finite plane/torus section seed",
            ));
        }
        let origin = torus.frame().origin();
        let axis = torus.frame().z();
        let normal = plane.frame().z();
        let (major, minor) = torus.radii();
        let [a, b, c] = components(axis);
        let [i, j, k] = components(normal);
        let y = [b * k - c * j, c * i - a * k, a * j - b * i];
        let h2 = dot(y, y);
        let q2 = dot(components(axis), components(normal)).sqr();
        let d = dot(delta(plane.frame().origin(), origin), components(normal));
        let v = Interval::point;
        if (h2 - v(p.angular()).sqr()).sign() != Some(Sign::Positive) {
            return Err(ambiguous());
        }
        let y_axis = axis
            .cross(normal)
            .normalized(p.angular())
            .ok_or_else(ambiguous)?;
        let x_axis = y_axis
            .cross(axis)
            .normalized(p.angular())
            .ok_or_else(ambiguous)?;
        let height = (plane.frame().origin() - origin).dot(normal);
        let horizontal = normal.dot(x_axis);
        let axial = normal.dot(axis);
        // The two factors of h²y² are hρ ± (d - qz). Their extrema are
        // hR ± d ± r hypot(h,q). Certify their signs over the whole turn.
        let center = v(major) * sqrt_interval(h2);
        let swing = v(minor) * sqrt_interval(h2 + q2);
        let positive = |x: Interval| (x - v(p.linear())).sign() == Some(Sign::Positive);
        let signed = |x: Interval| match x.sign() {
            Some(Sign::Positive) => Ok(1.),
            Some(Sign::Negative) => Ok(-1.),
            _ => Err(ambiguous()),
        };
        let component = if oval {
            let sign = signed(d)?;
            let offset = d * v(sign);
            if !(positive(center + offset - swing)
                && positive(center - offset + swing)
                && positive(swing - center + offset))
            {
                return Err(ambiguous());
            }
            let amplitude = minor * horizontal.hypot(axial);
            let span = horizontal * major - sign * height + amplitude;
            let stretch = (span / (2. * amplitude)).sqrt();
            Component::Oval {
                sign,
                phase: (sign * axial).atan2(horizontal),
                stretch,
                span,
            }
        } else {
            if !(positive(center + d - swing) && positive(center - d - swing)) {
                return Err(ambiguous());
            }
            Component::Separate {
                root: signed(dot(delta(seed, origin), y))?,
            }
        };
        // N_plane × N_torus = (h y / (ρ r)) dP/dv. On the oval
        // y and dv/dt change sign together so the orientation is global.
        let direction = match component {
            Component::EqualTube(_) => return Err(ambiguous()),
            Component::Pinched { .. } | Component::Band { .. } | Component::Twin { .. } => {
                return Err(ambiguous());
            }
            Component::Separate { root } => root,
            Component::Oval { .. } => 1.,
        };
        let section = Self {
            torus,
            x_axis,
            y_axis,
            height,
            horizontal,
            axial,
            component,
            orientation: if reverse { -direction } else { direction },
        };
        let point = section.eval(section.parameter(seed)).point;
        if !point.is_finite() || point.distance(seed) > p.linear() {
            return Err(Error::invalid_argument(
                "plane/torus seed is not on the selected component",
            ));
        }
        Ok(section)
    }

    /// Inverse parameter for a known point on this component. This does
    /// not compute a closest point for arbitrary off-carrier input.
    pub fn parameter(&self, point: Point3) -> f64 {
        let d = self.torus.frame().to_local(point);
        let rho = d.x.hypot(d.y);
        let v = d.z.atan2(rho - self.torus.radii().0);
        let angle = match self.component {
            Component::EqualTube(_) => {
                return self.orientation * d.z.atan2((rho - self.torus.radii().0).abs());
            }
            Component::Twin { range, .. } => {
                return range.normalize(
                    self.orientation * (point - self.torus.frame().origin()).dot(self.y_axis),
                );
            }
            Component::Band { mid, half, sides } => {
                let sine = ((v - mid) / half).clamp(-1., 1.);
                let y = (point - self.torus.frame().origin()).dot(self.y_axis);
                sine.atan2(y / self.band_scale(sine, mid, half, sides))
            }
            Component::Pinched { start, range, .. } => {
                let t = ((v - start) * self.orientation).rem_euclid(TAU);
                let dist = |x: f64| (range.lo - x).max(x - range.hi).max(0.);
                let t = [t, t - TAU, t + TAU]
                    .into_iter()
                    .min_by(|a, b| dist(*a).total_cmp(&dist(*b)))
                    .unwrap_or(t);
                return range.normalize(t);
            }
            Component::Separate { .. } => v,
            Component::Oval {
                sign,
                phase,
                stretch,
                span,
            } => {
                let (s, c) = (v - phase).sin_cos();
                let sine = (s.atan2(c) * 0.5).sin() / stretch;
                let factor = self.horizontal * rho + sign * (self.height - self.axial * d.z);
                let y = (point - self.torus.frame().origin()).dot(self.y_axis);
                sine.atan2(self.horizontal * y / (span * factor).sqrt())
            }
        };
        (self.orientation * angle).rem_euclid(TAU)
    }

    /// Evaluate position and tangent directly from the two support equations.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        let angle = self.orientation * t;
        let (sin_t, cos_t) = angle.sin_cos();
        // On an oval, substitute sin((v-phase)/2) = stretch sin(t).
        // The vanishing factor becomes span cos²(t), so y and dy have
        // no square-root singularity at either turning point.
        let (v, dv) = match self.component {
            Component::EqualTube(arm) => return arm.eval(self, t),
            Component::Twin { side, .. } => return self.twin_eval(t, side),
            Component::Band { mid, half, .. } => (mid + half * sin_t, half * cos_t),
            Component::Pinched { start, .. } => (start + angle, 1.),
            Component::Separate { .. } => (angle, 1.),
            Component::Oval { stretch, phase, .. } => {
                let s = stretch * sin_t;
                (
                    phase + 2. * s.asin(),
                    2. * stretch * cos_t / ((1. - s) * (1. + s)).sqrt(),
                )
            }
        };
        let (s, c) = v.sin_cos();
        let (major, minor) = self.torus.radii();
        let rho = major + minor * c;
        let z = minor * s;
        let x = (self.height - self.axial * z) / self.horizontal;
        let dz = minor * c * dv;
        let drho = -z * dv;
        let dx = -self.axial * dz / self.horizontal;
        let (y, dy) = match self.component {
            Component::EqualTube(arm) => return arm.eval(self, t),
            Component::Twin { side, .. } => return self.twin_eval(t, side),
            Component::Band { mid, half, sides } => {
                let scale = self.band_scale(sin_t, mid, half, sides);
                let derivative =
                    half * (x * self.axial * minor * c / self.horizontal - rho * z) / scale;
                (cos_t * scale, derivative)
            }
            Component::Pinched { side, scale, .. } => {
                // hρ - side*(d-qz) = 2r hypot(h,q) sin²(angle/2).
                let other = self.horizontal * rho + side * (self.height - self.axial * z);
                let derivative = self.horizontal * drho - side * self.axial * dz;
                let k = scale * other.sqrt();
                let (s, c) = (angle * 0.5).sin_cos();
                (s * k, 0.5 * k * (c + s * derivative / other))
            }
            Component::Separate { root } => {
                let y = root * ((rho - x) * (rho + x)).sqrt();
                (y, (rho * drho - x * dx) / y)
            }
            Component::Oval { sign, span, .. } => {
                let factor = self.horizontal * rho + sign * (self.height - self.axial * z);
                let derivative = self.horizontal * drho - sign * self.axial * dz;
                let scale = (span * factor).sqrt() / self.horizontal;
                (
                    cos_t * scale,
                    scale * (-sin_t + cos_t * derivative / (2. * factor)),
                )
            }
        };
        let f = self.torus.frame();
        CurveDerivs {
            point: f.origin() + self.x_axis * x + self.y_axis * y + f.z() * z,
            d1: (self.x_axis * dx + self.y_axis * dy + f.z() * dz) * self.orientation,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_math::Frame;
    use proptest::prelude::*;

    const P: Precision = Precision::DEFAULT;

    #[test]
    fn oval_rejects_both_tangencies_and_separated_sections() -> Result<()> {
        let torus = Torus::new(Frame::WORLD, 3., 1., &P)?;
        for x in [
            0.,
            1.,
            2.,
            2. + P.default_local(),
            4. - P.default_local(),
            4.,
        ] {
            let plane = Plane::new(Frame::from_axis(Point3::new(x, 0., 0.), Vec3::X, &P)?);
            let seed = Point3::new(x, (16. - x * x).sqrt(), 0.);
            assert!(TorusSection::oval(plane, torus, seed, false, &P).is_err());
        }
        Ok(())
    }

    #[test]
    fn tangency_small_separation_and_wrong_seed_are_rejected() -> Result<()> {
        let torus = Torus::new(Frame::WORLD, 3., 1., &P)?;
        for x in [2., 2. - P.default_local(), 3.] {
            let plane = Plane::new(Frame::from_axis(Point3::new(x, 0., 0.), Vec3::X, &P)?);
            let seed = Point3::new(x, (16. - x * x).sqrt(), 0.);
            assert!(TorusSection::new(plane, torus, seed, false, &P).is_err());
        }
        let plane = Plane::new(Frame::from_axis(Point3::ORIGIN, Vec3::X, &P)?);
        for seed in [
            Point3::ORIGIN,
            Point3::new(0., 3., 0.),
            Point3::new(0., f64::NAN, 0.),
        ] {
            assert!(TorusSection::new(plane, torus, seed, false, &P).is_err());
        }
        Ok(())
    }

    proptest! {
        #[test]
        fn oval_turns_are_regular_and_preserve_both_supports(
            azimuth in 0.0..TAU,
            tilt in 0.0..TAU,
            translation in prop::array::uniform3(-2.0..2.0),
            radius in 0.01f64..2.,
            offset in -0.95f64..0.95,
            slope in -1.0f64..1.,
            t in -TAU..TAU,
            reverse in any::<bool>(),
        ) {
            let (s,c) = azimuth.sin_cos();
            let (v,w) = tilt.sin_cos();
            let [x,y,z] = translation;
            let frame = Frame::new(Point3::new(x,y,z), Vec3::new(c*v,s*v,w), Vec3::new(-s,c,0.), &P)?;
            let major = 3.*radius;
            let torus = Torus::new(frame, major, radius, &P)?;
            for side in [-1.,1.] {
                let x = side*(major+radius*offset);
                let plane = Plane::new(Frame::from_axis(frame.origin()+frame.x()*x, frame.x()+frame.z()*slope, &P)?);
                let normal = plane.frame().z();
                let seed = frame.to_world(Vec3::new(x, ((major+radius).powi(2) - x*x).sqrt(),0.));
                let curve = TorusSection::oval(plane, torus, seed, reverse, &P)?;
                for parameter in [t, TAU*0.25, TAU*0.75] {
                    let q = curve.eval(parameter);
                    prop_assert!(curve.eval(curve.parameter(q.point)).point.distance(q.point) < P.solver());
                    let d = frame.to_local(q.point);
                    prop_assert!((q.point - plane.frame().origin()).dot(normal).abs() < P.solver());
                    prop_assert!(((d.x.hypot(d.y)-major).hypot(d.z)-radius).abs() < P.solver());
                    let u = d.y.atan2(d.x);
                    let center = frame.to_world(Vec3::new(major*u.cos(),major*u.sin(),0.));
                    let tangent = normal.cross(q.point-center);
                    prop_assert!(q.d1.length() > P.linear());
                    prop_assert_eq!(tangent.dot(q.d1).is_sign_negative(), reverse);
                    prop_assert!(tangent.cross(q.d1).length() < P.solver());
                }
            }
        }

        #[test]
        fn regular_components_have_exact_inverse_and_oriented_tangent(
            azimuth in 0.0..TAU,
            tilt in 0.0..TAU,
            translation in prop::array::uniform3(-2.0..2.0),
            radius in 0.01f64..2.,
            offset in -0.5f64..0.5,
            slope in -1.0f64..1.,
            t in -TAU..TAU,
            reverse in any::<bool>(),
        ) {
            let (s,c) = azimuth.sin_cos();
            let (v,w) = tilt.sin_cos();
            let [x,y,z] = translation;
            let frame = Frame::new(Point3::new(x,y,z), Vec3::new(c*v,s*v,w), Vec3::new(-s,c,0.), &P)?;
            let major = 3.*radius;
            let torus = Torus::new(frame, major, radius, &P)?;
            let x = radius*offset;
            let plane = Plane::new(Frame::from_axis(frame.origin()+frame.x()*x, frame.x()+frame.z()*slope, &P)?);
            let normal = plane.frame().z();
            for sign in [-1.,1.] {
                let y = sign * ((major+radius).powi(2) - x*x).sqrt();
                let seed = frame.to_world(Vec3::new(x,y,0.));
                let curve = TorusSection::new(plane, torus, seed, reverse, &P)?;
                let q = curve.eval(t);
                prop_assert!(curve.eval(curve.parameter(q.point)).point.distance(q.point) < P.solver());
                let d = frame.to_local(q.point);
                prop_assert!((q.point - plane.frame().origin()).dot(normal).abs() < P.solver());
                prop_assert!(((d.x.hypot(d.y)-major).hypot(d.z)-radius).abs() < P.solver());
                let u = d.y.atan2(d.x);
                let center = frame.to_world(Vec3::new(major*u.cos(),major*u.sin(),0.));
                let tangent = normal.cross(q.point-center);
                prop_assert_eq!(tangent.dot(q.d1).is_sign_negative(), reverse);
                prop_assert!(tangent.cross(q.d1).length() < P.solver());
            }
        }
    }
}
