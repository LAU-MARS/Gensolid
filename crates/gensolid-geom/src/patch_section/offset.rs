//! A normal offset is not itself a rational patch. Use the displaced
//! differential in the implicit graph and in the interval Newton boxes.
use super::*;
use crate::Cylinder;

type Vector = [I; 3];

fn dot(a: Vector, b: Vector) -> I {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl Graph {
    // F = x²+y²-R², (x,y) measured perpendicular to the cylinder.
    // Direct interval squaring loses the cancellation along a winding
    // section. Bound the change from the central residual by the mean
    // value formula instead, including all intervening knot spans.
    pub(super) fn certify_offset(&self, s: &NormalOffset, w: &Window) -> Result<bool> {
        let frame = self.cutter.frame;
        let vector = |v: Vec3| [v.x, v.y, v.z].map(I::point);
        let x = vector(frame.x());
        let y = vector(frame.y());
        let o = vector(frame.origin() - Point3::ORIGIN);
        let local = |a: Vector| {
            let q = std::array::from_fn(|i| a[i] - o[i]);
            [dot(q, x), dot(q, y)]
        };
        let t = I::new(w.lo, w.hi).ok_or_else(bad)?;
        let r = I::new(w.a, w.b).ok_or_else(bad)?;
        let [u, v] = self.axes((t, r));
        let bounds = s.enclose(u, v)?;
        let [a, b] = local(bounds.point);
        let derivative = |d| I::point(2.) * (a * dot(d, x) + b * dot(d, y));
        let [dt, dr] = self.axes((derivative(bounds.du), derivative(bounds.dv)));
        let orient = |d: I| if self.positive { d } else { -d };
        if !positive(orient(dr)) {
            return Ok(false);
        }
        let mid = I::point(w.lo.midpoint(w.hi));
        let center = I::point(w.a.midpoint(w.b));
        let [u, v] = self.axes((mid, center));
        let [a, b] = local(s.enclose(u, v)?.point);
        let f = a.sqr() + b.sqr() - I::point(self.cutter.radius).sqr();
        let side = |r| orient(f + dt * (t - mid) + dr * (I::point(r) - center));
        Ok(positive(-side(w.a)) && positive(side(w.b)))
    }
}

fn validate(s: &NormalOffset, uv: impl Iterator<Item = [f64; 2]>) -> Result<()> {
    let (u, v) = s.ranges();
    if s.direction().is_some() || u.periodic || v.periodic {
        return Err(bad());
    }
    for xy in uv {
        if xy
            .into_iter()
            .zip([u, v])
            .any(|(x, r)| !x.is_finite() || x < r.lo || x > r.hi)
        {
            return Err(bad());
        }
    }
    Ok(())
}

impl PatchSection {
    /// Select one transverse root on an offset extrusion. The complete
    /// oriented chart, including its construction limits, must lie on it.
    pub fn extrusion_cylinder(
        surface: &NormalOffset,
        cylinder: Cylinder,
        sense: f64,
        chart: &[Point3],
        p: &Precision,
    ) -> Result<Self> {
        let (curve, range, knots) =
            crate::normal_offset::CylinderSpine::new(surface, cylinder, sense, chart, p)?;
        Ok(Self {
            equation: Equation::Extrusion(Box::new(curve)),
            knots,
            range,
            reversed: false,
        })
    }

    pub(crate) fn extrusion(&self) -> Option<&crate::normal_offset::CylinderSpine> {
        match &self.equation {
            Equation::Extrusion(c) => Some(c),
            _ => None,
        }
    }

    /// Certify the ordered finite intersection of two normal offsets.
    /// Each witness is (u,v) on the first and (s,r) on the second.
    pub fn between_offsets(
        a: &NormalOffset,
        b: &NormalOffset,
        uvst: &[[f64; 4]],
        p: &Precision,
    ) -> Result<Self> {
        if !(2..=4096).contains(&uvst.len()) {
            return Err(bad());
        }
        validate(a, uvst.iter().map(|x| [x[0], x[1]]))?;
        validate(b, uvst.iter().map(|x| [x[2], x[3]]))?;
        Self::sheets(
            Sheet::Offset(Box::new(a.clone())),
            Sheet::Offset(Box::new(b.clone())),
            uvst,
            p,
        )
    }

    /// Certify a transverse cylindrical cut of a normal offset. The UV
    /// witnesses identify a branch, including its two finite limits.
    pub fn offset_cylinder(
        surface: &NormalOffset,
        cylinder: Cylinder,
        uv: &[[f64; 2]],
        p: &Precision,
    ) -> Result<Self> {
        if !(2..=4096).contains(&uv.len()) {
            return Err(bad());
        }
        validate(surface, uv.iter().copied())?;
        let (u, v) = surface.ranges();
        let last = uv.len() - 1;
        let du = (uv[0][0] - uv[last][0]).abs() / (u.hi - u.lo);
        let dv = (uv[0][1] - uv[last][1]).abs() / (v.hi - v.lo);
        let first = du.total_cmp(&dv).is_gt();
        for u_first in [first, !first] {
            let graph = Graph {
                patch: Sheet::Offset(Box::new(surface.clone())),
                cutter: Cutter::new(&Surface::Cylinder(cylinder))?,
                u_first,
                positive: true,
                max_distance: p.solver(),
            };
            if let Ok(section) = Self::build(graph, uv, p)
                && uv.iter().all(|&[u, v]| {
                    let q = section.eval(section.parameter(u, v));
                    q.point.is_finite()
                        && q.d1.is_finite()
                        && q.point.distance(surface.eval(u, v).point) <= p.linear()
                })
            {
                return Ok(section);
            }
        }
        Err(bad())
    }

    /// Whether this finite section was constructed on an offset patch.
    pub fn is_offset(&self) -> bool {
        let sheet = match &self.equation {
            Equation::Extrusion(_) => return true,
            Equation::Scalar { graph, .. } => &graph.patch,
            Equation::Pair(system) => &system.a,
        };
        matches!(sheet, Sheet::Offset(_))
    }
}
