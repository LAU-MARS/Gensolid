//! Exact restriction of any B-spline to one parameter interval. Only basis
//! functions whose support overlaps the requested interval contribute.
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::BCurve;
use gensolid_math::{Interval, Sign};
use parasolid_core::brep::SurfaceKind;

// Only a constant-speed isoparameter on a periodic analytic axis may
// continue past a nonperiodic UV domain. Keep the angle unwrapped so
// that the short crossing has the correct sense and derivative.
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
    let delta = if same(a.y, b.y)
        && matches!(
            surface,
            SurfaceKind::Cylinder { .. }
                | SurfaceKind::Cone { .. }
                | SurfaceKind::Sphere { .. }
                | SurfaceKind::Torus { .. }
        ) {
        b.x - a.x
    } else if same(a.x, b.x)
        && matches!(
            surface,
            SurfaceKind::Torus { .. } | SurfaceKind::Spun { .. }
        )
    {
        b.y - a.y
    } else {
        return parameter_curve(c, span, p);
    };
    let i = Interval::point;
    let turn = i(std::f64::consts::TAU);
    let width = r.hi - r.lo;
    let sweep = (i(span[1]) - i(span[0])) * i(delta.abs()) * super::lift::inv(i(width))?;
    let difference = i(delta.abs()) - turn;
    if difference.lo() < -p.angular()
        || difference.hi() > p.angular()
        || (turn + i(p.angular()) - sweep).sign() != Some(Sign::Positive)
        || span[0] < r.lo - width
        || span[1] > r.hi + width
    {
        return Err(Error::unimplemented("XT angular trim is not a single turn"));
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
