//! Sample spline isoparameters on cylindrical seams in model space.
//! A straight UV trim can wind around the axis many times in XYZ.

use super::{Nodes, frame, link, scalar};
use gensolid_core::Precision;
use gensolid_geom::{BCurve, BSurface};
use gensolid_math::{Frame, Point3};
use parasolid_core::RawNode;
use std::f64::consts::TAU;

pub(super) fn isoparameter(
    nodes: &Nodes<'_>,
    fin: &RawNode,
    s: &BSurface,
    uv: &BCurve,
    range: Option<(f64, f64)>,
    fine: bool,
) -> Option<Vec<Point3>> {
    if uv.degree() != 1 || uv.points().len() != 2 {
        return None;
    }
    let mate = link(nodes, fin, "radial_fin")?;
    let face = link(nodes, link(nodes, mate, "loop_ref")?, "face_ref")?;
    let cylinder = link(nodes, face, "surface_ref")?;
    if cylinder.node_type != 51 {
        return None;
    }
    let axis = frame(cylinder, "origin", "axis")?;
    let radius = scalar(cylinder, "radius")?;
    let edge = link(nodes, fin, "edge_ref")?;
    let tol = Precision::DEFAULT;
    let precision = scalar(edge, "precision")
        .unwrap_or(tol.linear())
        .max(tol.linear());
    let domain = uv.range();
    let (a, b) = range.unwrap_or((domain.lo, domain.hi));
    if !(domain.lo..=domain.hi).contains(&a) || !(domain.lo..=domain.hi).contains(&b) {
        return None;
    }
    // Equal control coordinates identify an exact isoparameter even for
    // rational straight trims. Do not straighten a sloping trim.
    let [p, q] = uv.points() else {
        return None;
    };
    let fixed_u = p.x.total_cmp(&q.x).is_eq();
    if !fixed_u && !p.y.total_cmp(&q.y).is_eq() {
        return None;
    }
    let (a, b) = (uv.eval(a).point, uv.eval(b).point);
    let (x, y, fixed) = if fixed_u {
        (a.y, b.y, a.x)
    } else {
        (a.x, b.x, a.y)
    };
    let iso = s.iso_curve(fixed_u, fixed).ok()?;
    let domain = iso.range();
    if x.min(y) < domain.lo || x.max(y) > domain.hi {
        return None;
    }
    let mut samples = sample_spans(&iso, x.min(y), x.max(y), fine)?;
    if y < x {
        samples.reverse();
    }
    winding(axis, radius, precision, &samples).then_some(samples)
}

// A cylinder can also meet a spline along a generator or short arc.
// Restrict this sampling to turns with axial travel on both carriers.
fn winding(axis: Frame, radius: f64, precision: f64, samples: &[Point3]) -> bool {
    let Some(&first) = samples.first() else {
        return false;
    };
    let first = axis.to_local(first);
    let mut previous = first;
    let mut sweep = 0.;
    for &sample in samples {
        let d = axis.to_local(sample);
        if !d.is_finite() || (d.x.hypot(d.y) - radius).abs() > precision {
            return false;
        }
        sweep += (previous.x * d.y - previous.y * d.x).atan2(previous.x * d.x + previous.y * d.y);
        previous = d;
    }
    sweep.abs() + Precision::DEFAULT.angular() >= TAU && (previous.z - first.z).abs() > precision
}

fn sample_spans(curve: &BCurve, a: f64, b: f64, fine: bool) -> Option<Vec<Point3>> {
    // Resolve each nonempty knot span independently, including short end
    // spans on a trimmed rational helix. Preserve finer existing sampling.
    let intervals = if fine { 40 } else { 20 };
    let mut points = vec![curve.eval(a).point];
    for pair in curve.knots().windows(2) {
        let (lo, hi) = (pair[0].max(a), pair[1].min(b));
        if lo >= hi {
            continue;
        }
        if points.len() + intervals > 4097 {
            return None;
        }
        for i in 1..intervals {
            let t = lo + (hi - lo) * i as f64 / intervals as f64;
            points.push(curve.eval(t).point);
        }
        points.push(curve.eval(hi).point);
    }
    (points.len() > if fine { 193 } else { 25 }).then_some(points)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_refine_winding_cylindrical_edges() {
        let p = Precision::DEFAULT.linear();
        let mut samples = (0..=64)
            .map(|i| {
                let t = i as f64 / 32.;
                Point3::new((TAU * t).cos(), (TAU * t).sin(), t)
            })
            .collect::<Vec<_>>();
        assert!(winding(Frame::WORLD, 1., p, &samples));
        assert!(!winding(Frame::WORLD, 1., p, &samples[..9]));
        samples.reverse();
        assert!(winding(Frame::WORLD, 1., p, &samples));
        assert!(!winding(Frame::WORLD, 2., p, &samples));
        for sample in &mut samples {
            sample.z = 0.;
        }
        assert!(!winding(Frame::WORLD, 1., p, &samples));
    }

    #[test]
    fn trimmed_sampling_keeps_each_nonempty_knot_interval() -> gensolid_core::Result<()> {
        let curve = BCurve::new(
            1,
            vec![0., 0., 0.2, 0.21, 1., 1.],
            vec![
                Point3::ORIGIN,
                Point3::new(1., 0., 0.),
                Point3::new(1., 1., 0.),
                Point3::new(2., 1., 0.),
            ],
            None,
        )?;
        let path = sample_spans(&curve, 0.1, 0.7, false)
            .ok_or_else(|| gensolid_core::Error::internal("missing refined display samples"))?;
        assert_eq!(path.first(), Some(&curve.eval(0.1).point));
        assert_eq!(path.last(), Some(&curve.eval(0.7).point));
        for t in [0.2, 0.21] {
            assert!(
                path.iter()
                    .any(|p| p.distance(curve.eval(t).point) <= Precision::DEFAULT.solver())
            );
        }
        assert!(
            path.windows(2)
                .all(|w| w[0].distance(w[1]) > Precision::DEFAULT.solver())
        );
        Ok(())
    }
}
