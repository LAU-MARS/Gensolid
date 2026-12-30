//! Last resort for edges whose two UV trims need the importer's support
//! geometry. Keep both success and failure local to a single preview.

use gensolid_geom::Curve;
use gensolid_math::Point3;
use std::cell::OnceCell;
use std::collections::BTreeMap;

pub(super) struct FinTraces<'a> {
    input: &'a [u8],
    curves: OnceCell<Option<BTreeMap<u32, Curve>>>,
}

impl<'a> FinTraces<'a> {
    pub(super) fn new(input: &'a [u8]) -> Self {
        Self {
            input,
            curves: OnceCell::new(),
        }
    }

    pub(super) fn samples(&self, node: u32, fine: bool) -> Option<Vec<Point3>> {
        let curves = self
            .curves
            .get_or_init(|| crate::import::fin_traces(self.input).ok());
        let curve = curves.as_ref()?.get(&node)?;
        let range = curve.range();
        // Keep every nonempty span, even across very short features. The
        // face reader replaces the ends with the original XT vertex IDs.
        let knots = curve.parameter_knots()?;
        let spans = knots
            .windows(2)
            .filter(|s| s[0].max(range.lo) < s[1].min(range.hi))
            .count();
        // Bound the display budget before allocating. A refinement pass
        // must never discard a trace already drawable at normal density.
        const MAX_SEGMENTS: usize = 4096;
        if spans == 0 || spans > MAX_SEGMENTS / 12 {
            return None;
        }
        let steps = if fine {
            96.min(MAX_SEGMENTS / spans)
        } else {
            12
        };
        let mut points = Vec::new();
        for span in knots.windows(2) {
            let lo = span[0].max(range.lo);
            let hi = span[1].min(range.hi);
            if lo >= hi {
                continue;
            }
            for i in 0..steps {
                points.push(curve.eval(lo + (hi - lo) * i as f64 / steps as f64).point);
            }
        }
        points.push(curve.eval(range.hi).point);
        Some(points)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::preview::{Nodes, edge_samples, read_document};
    use gensolid_core::{Error, Result};

    #[test]
    fn missing_local_samples_recover_the_same_directed_fin_trace() -> Result<()> {
        for (input, periodic) in [
            (
                &include_bytes!("../../../../corpus/automate-smoke/14275.x_t")[..],
                true,
            ),
            (
                &include_bytes!("../../../../corpus/automate-smoke/351272.x_t")[..],
                false,
            ),
        ] {
            let doc = read_document(input)?;
            let mut nodes: Nodes = doc.nodes.iter().map(|n| (n.index, n)).collect();
            let (id, curve) = crate::import::fin_traces(input)?
                .into_iter()
                .find(|(_, c)| matches!(c, Curve::SurfaceTrace(_)) == periodic)
                .ok_or_else(|| Error::internal("missing fixture trace"))?;
            assert_eq!(curve.range().periodic, periodic);
            let edge = nodes[&id];
            assert_eq!(edge.node_type, 16);
            let traces = FinTraces::new(input);
            assert!(edge_samples(&nodes, edge, false, &traces).is_some());
            assert!(traces.curves.get().is_none());
            // Withhold the surface-curve bases from the display path only.
            // The independently decoded XT still contains both original fins.
            nodes.retain(|_, n| n.node_type != 137);
            assert!(edge_samples(&nodes, edge, false, &FinTraces::new(&[])).is_none());
            let (samples, reverse) = edge_samples(&nodes, edge, false, &traces)
                .ok_or_else(|| Error::internal("missing recovered trace"))?;
            assert!(!reverse);
            assert!(samples.len() > 2 && samples.iter().all(|p| p.is_finite()));
            assert_eq!(samples.first(), Some(&curve.eval(curve.range().lo).point));
            assert_eq!(samples.last(), Some(&curve.eval(curve.range().hi).point));
            assert!(
                traces
                    .samples(id, true)
                    .is_some_and(|p| p.len() >= samples.len())
            );
            assert!(traces.samples(0, false).is_none());
        }
        Ok(())
    }
}
