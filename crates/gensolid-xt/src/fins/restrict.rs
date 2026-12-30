//! Exact restriction of any B-spline to one parameter interval. Only basis
//! functions whose support overlaps the requested interval contribute.
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::BCurve;
use gensolid_math::{Interval, Sign};
use parasolid_core::brep::SurfaceKind;

// The active knot interval excludes the extra knots of an unclamped
// periodic axis. Count multiplicities from each end without expanding
// the surface's full knot vectors for every incident trim.
fn spline_period(knots: &[f64], multiplicities: &[u16], degree: usize) -> Result<Interval> {
    let ends = |reverse: bool| {
        let mut skip = degree;
        for i in 0..knots.len() {
            let k = if reverse { knots.len() - 1 - i } else { i };
            let count = usize::from(*multiplicities.get(k)?);
            if skip < count {
                return Some(Interval::point(knots[k]));
            }
            skip -= count;
        }
        None
    };
    let (Some(a), Some(b)) = (ends(false), ends(true)) else {
        return Err(Error::parse("missing XT periodic surface knot"));
    };
    let span = b - a;
    if span.sign() != Some(Sign::Positive) {
        return Err(Error::parse("invalid XT surface period"));
    }
    Ok(span)
}

// A constant-speed isoparameter can continue past its finite UV domain
// on a verified periodic support. Keep the coordinate unwrapped so the
// short crossing has the correct sense and derivative.
pub(super) fn on_surface(
    c: &BCurve,
    span: [f64; 2],
    surface: &SurfaceKind,
    p: &Precision,
) -> Result<BCurve> {
    let r = c.range();
    if r.periodic
        || (span[0] >= r.lo && span[1] <= r.hi)
        || c.degree() != 1
        || c.points().len() != 2
        || c.weights().is_some_and(|w| !same(w[0], w[1]))
    {
        return parameter_curve(c, span, p);
    }
    let a = c.points()[0];
    let b = c.points()[1];
    let i = Interval::point;
    let angle = i(std::f64::consts::TAU);
    let (delta, turn, slack) = if let SurfaceKind::Nurbs(n) = surface {
        let (delta, period) = if n.u_periodic && same(a.y, b.y) {
            (
                b.x - a.x,
                spline_period(
                    &n.u_knots,
                    &n.u_knot_multiplicities,
                    usize::from(n.u_degree),
                )?,
            )
        } else if n.v_periodic && same(a.x, b.x) {
            (
                b.y - a.y,
                spline_period(
                    &n.v_knots,
                    &n.v_knot_multiplicities,
                    usize::from(n.v_degree),
                )?,
            )
        } else {
            return parameter_curve(c, span, p);
        };
        (delta, period, (period * i(p.angular())).lo())
    } else if same(a.y, b.y)
        && matches!(
            surface,
            SurfaceKind::Cylinder { .. }
                | SurfaceKind::Cone { .. }
                | SurfaceKind::Sphere { .. }
                | SurfaceKind::Torus { .. }
        )
    {
        (b.x - a.x, angle, p.angular())
    } else if same(a.x, b.x)
        && matches!(
            surface,
            SurfaceKind::Torus { .. } | SurfaceKind::Spun { .. }
        )
    {
        (b.y - a.y, angle, p.angular())
    } else {
        return parameter_curve(c, span, p);
    };
    let width = r.hi - r.lo;
    let sweep = (i(span[1]) - i(span[0])) * i(delta.abs()) * super::lift::inv(i(width))?;
    let difference = i(delta.abs()) - turn;
    if difference.lo() < -slack
        || difference.hi() > slack
        || (turn + i(slack) - sweep).sign() != Some(Sign::Positive)
        || span[0] < r.lo - width
        || span[1] > r.hi + width
    {
        return Err(Error::unimplemented(
            "XT periodic trim is not a single turn",
        ));
    }
    let poles = span.map(|t| a + (b - a) * ((t - r.lo) / width));
    BCurve::new(
        1,
        vec![span[0], span[0], span[1], span[1]],
        poles.to_vec(),
        None,
    )
}

/// Multiplicity uses exact knot representations with signed zeros unified.
pub(super) fn same(a: f64, b: f64) -> bool {
    (a + 0.).to_bits() == (b + 0.).to_bits()
}

/// Keep a periodic flag only for an entire transmitted period with an
/// exact UV join. The finite restriction of an arc remains nonperiodic.
pub(super) fn parameter_curve(c: &BCurve, [lo, hi]: [f64; 2], p: &Precision) -> Result<BCurve> {
    let r = c.range();
    // Nonperiodic UV limits can overrun a clamped end. The continuation
    // is still subject to the support-domain, endpoint and paired-tube
    // checks. Neither extrapolation nor a UV clamp can replace those tests.
    if !r.periodic
        && (lo < r.lo || hi > r.hi)
        && (Interval::point(hi.min(r.hi)) - Interval::point(lo.max(r.lo))).sign()
            == Some(Sign::Positive)
    {
        let mut extended = c.clone();
        if lo < r.lo {
            extended = extended.continued(lo)?;
        }
        if hi > r.hi {
            extended = extended.continued(hi)?;
        }
        return trim(&extended, [lo, hi]);
    }
    let (start, end) = if r.periodic && (lo < r.lo || hi > r.hi) {
        let start = r.normalize(lo);
        (start, start + (hi - lo))
    } else {
        (lo, hi)
    };
    if r.periodic && start >= r.lo && start < r.hi && end > r.hi && hi - lo <= r.hi - r.lo {
        // Splice the two exact restrictions at a degree-fold knot.
        // Only an exact UV join allows this without changing the trace.
        let period = r.hi - r.lo;
        let left = trim(c, [start, r.hi])?;
        let right = trim(c, [r.lo, end - period])?;
        let a = left.points()[left.points().len() - 1];
        let b = right.points()[0];
        if !same(a.x, b.x) || !same(a.y, b.y) || !same(a.z, b.z) {
            return Err(Error::unimplemented("XT UV seam is not continuous"));
        }
        let d = c.degree();
        let mut knots = left.knots()[..left.knots().len() - 1].to_vec();
        for w in right.knots()[d..].windows(2) {
            let t = w[1] + period;
            if w[1] > w[0] && t <= knots[knots.len() - 1] {
                return Err(Error::unimplemented("collapsed XT seam knot"));
            }
            knots.push(t);
        }
        let mut points = left.points().to_vec();
        points.extend_from_slice(&right.points()[1..]);
        let weights = match (left.weights(), right.weights()) {
            (None, None) => None,
            (Some(a), Some(b)) => {
                let mut weights = a.to_vec();
                let factor = a[a.len() - 1] / b[0];
                weights.extend(b[1..].iter().map(|x| x * factor));
                Some(weights)
            }
            _ => return Err(Error::internal("inconsistent XT split weights")),
        };
        return BCurve::new(d, knots, points, weights);
    }
    if start < r.lo || end > r.hi {
        return Err(Error::unimplemented(
            "XT PCurve trim crosses the parameter seam",
        ));
    }
    let curve = trim(c, [start, end])?;
    if r.periodic && same(start, r.lo) && same(end, r.hi) {
        let points = curve.points();
        let (a, b) = (points[0], points[points.len() - 1]);
        if same(a.x, b.x) && same(a.y, b.y) && same(a.z, b.z) {
            return curve.into_periodic(p);
        }
    }
    Ok(curve)
}

pub(super) fn trim(c: &BCurve, span: [f64; 2]) -> Result<BCurve> {
    let [lo, hi] = span;
    let range = c.range();
    if !lo.is_finite() || !hi.is_finite() || lo >= hi || lo < range.lo || hi > range.hi {
        return Err(Error::invalid_argument(
            "XT restriction exceeds spline domain",
        ));
    }
    let d = c.degree();
    let k = c.knots();
    let first = k.partition_point(|&x| x <= lo).saturating_sub(d + 1);
    let end = k.partition_point(|&x| x < hi);
    if first >= end || end > c.points().len() {
        return Err(Error::invalid_argument("empty XT spline restriction"));
    }
    let knots = &k[first..=end + d];
    // Extend the local control net outwards to full end multiplicities.
    // Added poles have support strictly outside the requested interval.
    let pad = |a: f64| d + 1 - knots.iter().take(d + 1).filter(|&&x| same(x, a)).count();
    let left = pad(knots[0]);
    let right = d + 1
        - knots
            .iter()
            .rev()
            .take(d + 1)
            .filter(|&&x| same(x, knots[knots.len() - 1]))
            .count();
    if first == 0 && end == c.points().len() && left == 0 && right == 0 {
        return c.trim(span);
    }
    fn padded<T: Copy>(values: &[T], left: usize, right: usize) -> Vec<T> {
        std::iter::repeat_n(values[0], left)
            .chain(values.iter().copied())
            .chain(std::iter::repeat_n(values[values.len() - 1], right))
            .collect()
    }
    let points = padded(&c.points()[first..end], left, right);
    let w = c.weights().map(|w| padded(&w[first..end], left, right));
    BCurve::new(d, padded(knots, left, right), points, w)?.trim(span)
}
