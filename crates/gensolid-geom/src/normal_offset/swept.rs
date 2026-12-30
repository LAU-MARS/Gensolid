//! Inverse maps and tangent contacts of transverse extrusion sections.
use super::*;
use gensolid_math::{Interval as I, Sign};

impl OffsetSection {
    pub(crate) fn is_graph(&self) -> bool {
        self.graph.is_some()
    }
    fn inverse(&self, eval: impl Fn(f64) -> CurveDerivs, q: Point3) -> f64 {
        let Ok(candidate) =
            project::closest_on_spline(&eval, self.range, &self.knots, q, &self.precision)
        else {
            return f64::NAN;
        };
        let mut t = candidate.param;
        // Chart coordinates need a more accurate inverse than a point
        // known only to lie in the geometric tolerance tube.
        for _ in 0..8 {
            let c = eval(t);
            let delta = (q - c.point).dot(c.d1) / c.d1.length_squared();
            let next = self.range.normalize(t + delta);
            if !next.is_finite()
                || next.to_bits() == t.to_bits()
                || q.distance(eval(next).point) >= q.distance(c.point)
            {
                break;
            }
            t = next;
        }
        t
    }
    pub(crate) fn parameter(&self, q: Point3) -> f64 {
        if let Some(t) = self.graph_parameter(q, false)
            && self.eval(t).point.distance(q) <= self.precision.solver()
        {
            return t;
        }
        self.inverse(|t| self.eval(t), q)
    }
    /// A construction chart can start or end on a continuation of the
    /// terminal tangent. Return the actual support limit, never extrapolate
    /// the spline or make a tangential extension into a model edge.
    pub fn projected_limit(&self, q: Point3, first: bool, p: &Precision) -> Result<f64> {
        let t = self.parameter(q);
        if !t.is_finite() || !q.is_finite() {
            return Err(unsupported());
        }
        let c = self.eval(t);
        let v = q - c.point;
        if v.length() <= p.solver() {
            return Ok(t);
        }
        let end = if first { self.range.lo } else { self.range.hi };
        let c = self.eval(end);
        let v = q - c.point;
        let d =
            c.d1.normalized(p.degenerate_length())
                .ok_or_else(unsupported)?
                * if first { -1. } else { 1. };
        let dot = I::point(v.x) * I::point(d.x)
            + I::point(v.y) * I::point(d.y)
            + I::point(v.z) * I::point(d.z);
        if dot.sign() != Some(Sign::Positive) || v.cross(d).length() > p.solver() {
            return Err(unsupported());
        }
        Ok(end)
    }
    pub(crate) fn contact(&self, t: f64, plane: bool, offset: f64) -> CurveDerivs {
        let (c, r, dr) = self.with_radius(t);
        if plane {
            CurveDerivs {
                point: c.point - self.plane.frame().z() * offset,
                d1: c.d1,
            }
        } else {
            CurveDerivs {
                point: c.point + r,
                d1: c.d1 + dr,
            }
        }
    }
    pub(crate) fn contact_parameter(&self, q: Point3, plane: bool, offset: f64) -> f64 {
        let seed = if plane {
            q + self.plane.frame().z() * offset
        } else {
            q
        };
        if let Some(t) = self.graph_parameter(seed, !plane)
            && self.contact(t, plane, offset).point.distance(q) <= self.precision.solver()
        {
            return t;
        }
        self.inverse(|t| self.contact(t, plane, offset), q)
    }
    pub(crate) fn verify_ball(
        &self,
        plane: crate::Plane,
        shift: f64,
        sweep_offset: f64,
        p: &Precision,
    ) -> Result<()> {
        let n = self.plane.frame().z();
        // For an extrusion require a right angle. A patch graph has
        // already proved transversality throughout its root set.
        if !(self.is_graph() || n == self.axis || n == -self.axis)
            || n != plane.frame().z()
            || !shift.is_finite()
            || shift.abs().to_bits() != sweep_offset.abs().to_bits()
            || sweep_offset.to_bits() != self.surface.distance.to_bits()
            || ((self.plane.frame().origin() - plane.frame().origin()).dot(n) - shift).abs()
                > p.solver()
            || (!self.is_graph() && self.knots.len() != 2)
        {
            return Err(unsupported());
        }
        Ok(())
    }
    pub(crate) fn plane_radial(&self, offset: f64) -> Vec3 {
        self.plane.frame().z() * (-offset)
    }
    // Used only on a perpendicular cut certified by verify_ball. The
    // orthogonal projection is nonexpansive. The certificate includes
    // |P'| + |d| |N'| and |P''| + |d| |N''| before cancellation.
    pub(crate) fn derivative_bounds(&self) -> [f64; 2] {
        let [u, _, uu, _, _] = self.surface.derivative_bounds();
        [u, uu]
    }
}
