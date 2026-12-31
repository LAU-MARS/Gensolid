//! Ball contacts on an offset extrusion cut by an offset cylinder.
use super::*;
use crate::normal_offset::CylinderSpine;

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Blend {
    pub(super) spine: CylinderSpine,
    pub(super) cylinder_second: bool,
    pub(super) offset: f64,
    pub(super) precision: Precision,
    pub(super) range: ParamRange,
    knots: Vec<f64>,
}

impl RollingBall {
    /// The section must be the certified intersection of the same signed
    /// offsets. The extrusion contact is confined to the original profile.
    pub fn on_extrusion_cylinder(
        section: &crate::PatchSection,
        cylinder: Cylinder,
        cylinder_offset: f64,
        extrusion_offset: f64,
        cylinder_second: bool,
        p: &Precision,
    ) -> Result<Self> {
        let spine = section.extrusion().ok_or_else(unsupported)?;
        let radial = Radial {
            support: Support::Cylinder(cylinder),
            offset: cylinder_offset,
        };
        if !cylinder_offset.is_finite()
            || cylinder_offset.abs().to_bits() != extrusion_offset.abs().to_bits()
            || extrusion_offset.to_bits() != spine.sheet.distance().to_bits()
            || !radial.matches(spine.cylinder, p)
        {
            return Err(unsupported());
        }
        let blend = Blend {
            spine: spine.clone(),
            cylinder_second,
            offset: cylinder_offset,
            precision: *p,
            range: section.range(),
            knots: section.knots().to_vec(),
        };
        let r = blend.contact_range(!cylinder_second);
        if (Interval::point(r.hi) - Interval::point(r.lo)).sign() != Some(Sign::Positive) {
            return Err(unsupported());
        }
        Ok(Self {
            spine: Spine::Extrusion(Box::new(blend)),
            radius: cylinder_offset.abs(),
            range: section.range(),
        })
    }
}

type Radii = [(Vec3, Vec3); 2];
impl Blend {
    pub(super) fn eval(&self, u: f64) -> (CurveDerivs, Radii) {
        let (c, r, dr) = self.spine.eval(u);
        let f = self.spine.cylinder.frame();
        let radial = |d: Vec3| {
            (f.x() * d.dot(f.x()) + f.y() * d.dot(f.y()))
                * (-self.offset.signum() / self.spine.cylinder.radius())
        };
        let radius = self.offset.abs();
        let mut contacts = [
            (r / radius, dr / radius),
            (radial(c.point - f.origin()), radial(c.d1)),
        ];
        if !self.cylinder_second {
            contacts.reverse();
        }
        (c, contacts)
    }
    pub(super) fn contact_range(&self, second: bool) -> ParamRange {
        if self.cylinder_second == second {
            return self.range;
        }
        let r = self.spine.sheet.ranges().0;
        let (lo, hi) = if self.spine.sign.is_sign_positive() {
            (r.lo, r.hi)
        } else {
            (-r.hi, -r.lo)
        };
        ParamRange::bounded(self.range.lo.max(lo), self.range.hi.min(hi))
    }
    pub(super) fn contact(&self, t: f64, second: bool) -> CurveDerivs {
        let (c, contacts) = self.eval(self.contact_range(second).normalize(t));
        let (r, dr) = contacts[usize::from(second)];
        CurveDerivs {
            point: c.point + r * self.offset.abs(),
            d1: c.d1 + dr * self.offset.abs(),
        }
    }
    pub(super) fn parameter(&self, q: Point3, second: bool) -> f64 {
        let r = self.contact_range(second);
        let eval = |t| self.contact(t, second);
        let Ok(hit) = project::closest_on_spline(eval, r, &self.knots, q, &self.precision) else {
            return f64::NAN;
        };
        let mut t = hit.param;
        for _ in 0..8 {
            let c = eval(t);
            let next = r.normalize(t + (q - c.point).dot(c.d1) / c.d1.length_squared());
            if !next.is_finite() || eval(next).point.distance(q) >= c.point.distance(q) {
                break;
            }
            t = next;
        }
        t
    }
}
