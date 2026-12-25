//! Local trimmed charts. Odd/even depth across constrained edges handles holes,
//! including nested trims, without a visibility bridge or a winding heuristic.

use super::{Boundary, Sample, Tri, edge, sides};
use gensolid_math::Point2;
use spade::{ConstrainedDelaunayTriangulation as Cdt, Triangulation};
use std::collections::{HashMap, HashSet};

#[derive(Clone)]
pub(super) struct Patch {
    pub samples: Vec<Sample>,
    pub tris: Vec<Tri>,
    pub constraints: Vec<[usize; 2]>,
    pub scale: [f64; 2],
}

impl Patch {
    /// Classify the dual graph starting with the outside face. Crossing a
    /// trim changes parity. A cut seam has a separate copy in each chart.
    pub fn triangulate(rings: &[Vec<Sample>], scale: [f64; 2]) -> Option<Self> {
        Self::with_interior(rings, scale, &[])
    }
    pub fn with_interior(
        rings: &[Vec<Sample>],
        scale: [f64; 2],
        interior: &[Sample],
    ) -> Option<Self> {
        let mut constraints = Vec::new();
        let mut samples = Vec::new();
        let mut seen = HashMap::<usize, Vec<(Point2, usize)>>::new();
        for ring in rings {
            let n = ring.len();
            if n < 3 {
                return None;
            }
            // A trim can touch itself at an XT vertex. Reuse that vertex,
            // but keep distinct UV copies separated by a whole period.
            let mut indices = Vec::with_capacity(n);
            for sample in ring {
                let visits = seen.entry(sample.id).or_default();
                let same = visits.iter().find(|(p, _)| {
                    (p.x - sample.p.x).hypot(p.y - sample.p.y)
                        <= gensolid_core::Precision::DEFAULT.solver()
                });
                if let Some(&(_, idx)) = same {
                    indices.push(idx);
                } else {
                    visits.push((sample.p, samples.len()));
                    indices.push(samples.len());
                    samples.push(*sample);
                }
            }
            for (&a, &b) in indices.iter().zip(indices.iter().cycle().skip(1)) {
                if a == b {
                    return None;
                }
                constraints.push([a, b]);
            }
        }
        if samples.len() < 3 {
            return None;
        }
        samples.extend_from_slice(interior);
        let mut result = Self {
            samples,
            tris: Vec::new(),
            constraints,
            scale,
        };
        result.rebuild()?;
        Some(result)
    }

    pub fn rebuild(&mut self) -> Option<()> {
        let samples = &self.samples;
        let constraints = &self.constraints;
        let scale = self.scale;
        let (min, _) = bounds(samples);
        let [sx, sy] = scale;
        let points = samples
            .iter()
            // Nearly axis-aligned frames can leave a component too small
            // for the CDT predicates. Treat underflow only in the working
            // chart. Never alter the XT parameters or shared 3D vertices.
            .map(|s| {
                spade::mitigate_underflow(spade::Point2::new(
                    (s.p.x - min.x) * sx,
                    (s.p.y - min.y) * sy,
                ))
            })
            .collect::<Vec<_>>();
        let edge_count = constraints.len();
        let mut conflict = false;
        let cdt =
            Cdt::<_>::try_bulk_load_cdt(points, constraints.clone(), |_| conflict = true).ok()?;
        if conflict || cdt.num_vertices() != samples.len() || cdt.num_constraints() != edge_count {
            return None;
        }
        let mut neighbors = vec![Vec::new(); cdt.num_all_faces()];
        for e in cdt.undirected_edges() {
            let (a, b) = (
                e.as_directed().face().index(),
                e.as_directed().rev().face().index(),
            );
            neighbors[a].push((b, e.is_constraint_edge()));
            neighbors[b].push((a, e.is_constraint_edge()));
        }
        let mut odd = vec![None; neighbors.len()];
        let outer = cdt.outer_face().index();
        let mut todo = vec![outer];
        odd[outer] = Some(false);
        while let Some(i) = todo.pop() {
            for &(j, crosses) in &neighbors[i] {
                let value = odd[i]? ^ crosses;
                if let Some(old) = odd[j] {
                    if value != old {
                        return None;
                    }
                } else {
                    odd[j] = Some(value);
                    todo.push(j);
                }
            }
        }
        let tris: Vec<Tri> = cdt
            .inner_faces()
            .filter(|f| odd[f.index()] == Some(true))
            .map(|face| face.vertices().map(|v| v.index()))
            .collect();
        if tris.is_empty() {
            return None;
        }
        self.tris = tris;
        Some(())
    }

    /// Keep boundary indices shared with the neighbouring face. Only the
    /// indices inside this patch's chart are duplicated at a parameter seam.
    pub fn global(&self) -> Vec<Tri> {
        self.tris
            .iter()
            .map(|t| t.map(|i| self.samples[i].id))
            .collect()
    }
}

/// Verify every sampled directed trim, not just triangle count or area.
/// Matching the source fins also fixes the sign for a projected display chart.
pub(super) fn orient(tris: &mut [Tri], loops: &Boundary) -> bool {
    let mut incidence = HashMap::new();
    for &t in tris.iter() {
        for (i, j) in sides(t) {
            if i == j {
                return false;
            }
            let counts = incidence.entry(edge(i, j)).or_insert([0u32; 2]);
            counts[usize::from(i > j)] += 1;
        }
    }
    let mut boundary = HashSet::new();
    for ((a, b), count) in incidence {
        match count {
            [1, 1] => {}
            [1, 0] => {
                boundary.insert((a, b));
            }
            [0, 1] => {
                boundary.insert((b, a));
            }
            _ => return false,
        }
    }
    let mut reverse = None;
    for ids in loops.iter().filter(|ids| ids.len() >= 2) {
        for (&a, &b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
            let flipped = if boundary.remove(&(a, b)) {
                false
            } else if boundary.remove(&(b, a)) {
                true
            } else {
                return false;
            };
            if reverse.is_some_and(|x| x != flipped) {
                return false;
            }
            reverse = Some(flipped);
        }
    }
    if reverse == Some(true) {
        for t in tris {
            t.swap(1, 2);
        }
    }
    boundary.is_empty()
}

pub(super) fn bounds(samples: &[Sample]) -> (Point2, Point2) {
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for s in samples {
        lo.x = lo.x.min(s.p.x);
        lo.y = lo.y.min(s.p.y);
        hi.x = hi.x.max(s.p.x);
        hi.y = hi.y.max(s.p.y);
    }
    (lo, hi)
}
