//! Closing ends of a regular cylinder/tube spine. The chart proper stays
//! on the regular open arm. A separately supplied termination may extend
//! the face to a collapsed contact, but never across it.
use super::*;

impl RollingBall {
    /// Extend a finite cylinder/torus chart to either of its incident
    /// common contacts. Each supplied point is a centre of the ball,
    /// not the contact itself. This operation does not extend any bound
    /// on derivatives beyond the previously certified regular chart.
    pub fn with_contact_limits(mut self, tips: [Option<Point3>; 2], p: &Precision) -> Result<Self> {
        if tips.iter().all(Option::is_none) {
            return Ok(self);
        }
        let Spine::Crossing { curve, contacts } = &mut self.spine else {
            return Err(unsupported());
        };
        let Path::CircleTube(c) = curve.as_ref() else {
            return Err(unsupported());
        };
        if self.range.periodic {
            return Err(unsupported());
        }
        let phase = c.contact_phase().ok_or_else(unsupported)?;
        let i = Interval::point;
        let positive = |v: Interval| v.sign() == Some(Sign::Positive);
        // Consecutive potential contacts are pi apart. The existing
        // regular interval must lie strictly inside the selected arm.
        let left = phase + PI * ((self.range.lo - phase) / PI).floor();
        let right = left + PI;
        if !positive(i(self.range.lo) - i(left)) || !positive(i(right) - i(self.range.hi)) {
            return Err(unsupported());
        }
        let mut ends = [None, None];
        for (j, (tip, t)) in tips.into_iter().zip([left, right]).enumerate() {
            let Some(q) = tip else { continue };
            let center = c.eval(t);
            let [(a, da), (b, db)] = contacts.each_ref().map(|k| k.eval(center));
            let gap = (a - b).length();
            if !q.is_finite()
                || !center.point.is_finite()
                || !center.d1.is_finite()
                || !da.is_finite()
                || !db.is_finite()
                || !positive(i(p.solver()) - i(q.distance(center.point)))
                || !positive(i(p.angular()) - i(gap))
                || !positive(i(p.solver()) - i(gap) * i(self.radius))
            {
                return Err(unsupported());
            }
            ends[j] = Some(t);
        }
        self.range = ParamRange::bounded(
            ends[0].unwrap_or(self.range.lo),
            ends[1].unwrap_or(self.range.hi),
        );
        **curve = Path::ClosedTube(c.clone(), ends);
        Ok(self)
    }
}
