//! Signed offsets of regular rational patches and extruded splines.
//! The normal is differentiated analytically. The constructor bounds
//! the original and displaced differential on every knot cell.
use crate::{
    BCurve, BSurface, CurveDerivs, ParamRange, ProjectionKind, SurfaceDerivs, SurfaceProjection,
    nurbs::{basis_derivatives, find_span},
    project,
};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Point3, Vec3};

mod certificate;
pub(crate) use certificate::CylinderSpine;
mod graph;
mod swept;
#[cfg(test)]
mod tests;

#[derive(Clone, Debug, PartialEq)]
enum Basis {
    Patch(BSurface),
    Sweep(BCurve, Vec3),
}

/// An oriented parallel surface `P + distance * normalize(Pu × Pv)`.
/// The original parameters and the signed side of the support are kept.
#[derive(Clone, Debug, PartialEq)]
pub struct NormalOffset {
    basis: Basis,
    distance: f64,
    bounds: [f64; 5],
}

fn unsupported() -> Error {
    Error::unimplemented("offset regularity not certified on the spline domain")
}

/// A transverse plane section of an offset patch or extrusion. At each
/// longitudinal parameter, the plane fixes one transverse coordinate.
#[derive(Clone, Debug, PartialEq)]
pub struct OffsetSection {
    surface: NormalOffset,
    plane: crate::Plane,
    axis: Vec3,
    graph: Option<f64>,
    range: ParamRange,
    knots: Vec<f64>,
    reverse: bool,
    precision: Precision,
}

impl OffsetSection {
    /// Bound an oriented subarc by the two profile parameters.
    pub fn new(
        s: &NormalOffset,
        plane: crate::Plane,
        ends: [f64; 2],
        p: &Precision,
    ) -> Result<Self> {
        use gensolid_math::{Interval as I, Sign};
        let Basis::Sweep(c, d) = &s.basis else {
            return Err(unsupported());
        };
        let n = plane.frame().z();
        let dot = I::point(n.x) * I::point(d.x)
            + I::point(n.y) * I::point(d.y)
            + I::point(n.z) * I::point(d.z);
        if (dot.sqr() - I::point(p.angular()).sqr()).sign() != Some(Sign::Positive)
            || ends
                .iter()
                .any(|&t| !t.is_finite() || t < c.range().lo || t > c.range().hi)
        {
            return Err(unsupported());
        }
        let [a, b] = ends;
        let reverse = match (I::point(b) - I::point(a)).sign() {
            Some(Sign::Positive) => false,
            Some(Sign::Negative) => true,
            _ => return Err(unsupported()),
        };
        let range = if reverse {
            ParamRange::bounded(-a, -b)
        } else {
            ParamRange::bounded(a, b)
        };
        let mut knots = vec![range.lo];
        for &k in c.knots() {
            let t = if reverse { -k } else { k };
            if t > range.lo && t < range.hi {
                knots.push(t);
            }
        }
        knots.push(range.hi);
        knots.sort_by(f64::total_cmp);
        knots.dedup_by(|a, b| a.to_bits() == b.to_bits());
        Ok(Self {
            surface: s.clone(),
            plane,
            axis: *d,
            graph: None,
            range,
            knots,
            reverse,
            precision: *p,
        })
    }
    /// Finite profile interval in section order.
    pub fn range(&self) -> ParamRange {
        self.range
    }
    /// Locations of the underlying polynomial joins in section order.
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }
    /// Evaluate the selected section and its oriented tangent.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        self.with_radius(t).0
    }
    pub(crate) fn with_radius(&self, t: f64) -> (CurveDerivs, Vec3, Vec3) {
        if self.is_graph() {
            return self.eval_graph(t);
        }
        let sign = if self.reverse { -1. } else { 1. };
        let (q, r, dr) = self.surface.with_radius(sign * self.range.normalize(t), 0.);
        let f = self.plane.frame();
        let project = |v: Vec3| self.axis * (v.dot(f.z()) / self.axis.dot(f.z()));
        (
            CurveDerivs {
                point: q.point - project(q.point - f.origin()),
                d1: (q.du - project(q.du)) * sign,
            },
            r,
            dr * sign,
        )
    }
}

struct Grid<'a> {
    points: &'a [Point3],
    weights: Option<&'a [f64]>,
    n: [usize; 2],
    degree: [usize; 2],
    knots: [&'a [f64]; 2],
    sweep: Option<Vec3>,
    periodic: [bool; 2],
}

impl Basis {
    fn grid(&self) -> Grid<'_> {
        match self {
            Self::Patch(s) => {
                let (du, dv) = s.degrees();
                let (nu, nv) = s.counts();
                let (u, v) = s.knots();
                let (ur, vr) = s.ranges();
                Grid {
                    points: s.points(),
                    weights: s.weights(),
                    degree: [du, dv],
                    n: [nu, nv],
                    knots: [u, v],
                    sweep: None,
                    periodic: [ur.periodic, vr.periodic],
                }
            }
            Self::Sweep(c, d) => Grid {
                points: c.points(),
                weights: c.weights(),
                degree: [c.degree(), 0],
                n: [c.points().len(), 1],
                knots: [c.knots(), &[0., 1.]],
                sweep: Some(*d),
                periodic: [c.range().periodic, false],
            },
        }
    }
}

impl NormalOffset {
    /// Signed distance measured along the basis surface's natural normal.
    pub(crate) fn distance(&self) -> f64 {
        self.distance
    }

    /// Offset a tensor-product patch. Refuses unresolved
    /// normal fields and focal singularities, including interior ones.
    pub fn new(patch: BSurface, distance: f64, p: &Precision) -> Result<Self> {
        Self::build(Basis::Patch(patch), distance, p)
    }

    /// Offset an extrusion in its original profile and distance parameters.
    pub fn swept(profile: BCurve, direction: Vec3, distance: f64, p: &Precision) -> Result<Self> {
        let d = direction
            .normalized(p.degenerate_length())
            .ok_or_else(unsupported)?;
        Self::build(Basis::Sweep(profile, d), distance, p)
    }

    fn build(basis: Basis, distance: f64, p: &Precision) -> Result<Self> {
        if !distance.is_finite() || distance.abs() <= p.linear() {
            return Err(Error::invalid_argument("invalid signed offset distance"));
        }
        let bounds = certificate::prove(&basis.grid(), distance, p)?;
        Ok(Self {
            basis,
            distance,
            bounds,
        })
    }

    /// Original parameter rectangle. Extrusions are unbounded along v.
    pub fn ranges(&self) -> (ParamRange, ParamRange) {
        match &self.basis {
            Basis::Patch(s) => s.ranges(),
            Basis::Sweep(c, ..) => (c.range(), ParamRange::UNBOUNDED),
        }
    }

    /// Piecewise upper bounds for |Su|, |Sv|, |Suu|, |Suv| and |Svv|.
    pub fn derivative_bounds(&self) -> [f64; 5] {
        self.bounds
    }

    /// True for an internal knot where a chord can cross a derivative jump.
    pub fn crosses_join(&self, a: Point3, b: Point3) -> bool {
        let grid = self.basis.grid();
        [(a.x, b.x), (a.y, b.y)]
            .into_iter()
            .enumerate()
            .any(|(axis, (x, y))| {
                let k = grid.knots[axis];
                let i = k.partition_point(|&t| t <= x.min(y));
                k.get(i).is_some_and(|&t| t < x.max(y)) && grid.degree[axis] != 0
            })
    }

    /// Evaluate the point and both partial derivatives. At knots the
    /// same one-sided convention is used as on the underlying spline.
    pub fn eval(&self, u: f64, v: f64) -> SurfaceDerivs {
        self.with_radius(u, v).0
    }
    fn with_radius(&self, u: f64, v: f64) -> (SurfaceDerivs, Vec3, Vec3) {
        let grid = self.basis.grid();
        let (ur, vr) = self.ranges();
        let (u, v) = (ur.normalize(u), vr.normalize(v));
        let [a, b] = grid.degree;
        let [ku, kv] = grid.knots;
        let i = find_span(grid.n[0] - 1, a, u, ku);
        let j = if b == 0 {
            0
        } else {
            find_span(grid.n[1] - 1, b, v, kv)
        };
        let s = basis_derivatives(i, u, a, 2, ku);
        let t = basis_derivatives(j, if b == 0 { 0. } else { v }, b, 2, kv);
        let index = |r: usize, l: usize| (i - a + r) * grid.n[1] + j - b + l;
        let o = grid.points[index(0, 0)];
        let weight = |k| grid.weights.map_or(1., |w| w[k]);
        let mut scale = 0f64;
        for r in 0..=a {
            for l in 0..=b {
                scale = scale.max(weight(index(r, l)));
            }
        }
        let mut h = [Vec3::ZERO; 6];
        let mut w = [0.; 6];
        for (r, _) in s[0].iter().enumerate() {
            for (l, _) in t[0].iter().enumerate() {
                let k = index(r, l);
                let q = grid.points[k] - o;
                let z = weight(k) / scale;
                for (n, (x, y)) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
                    .into_iter()
                    .enumerate()
                {
                    let f = s[x][r] * t[y][l] * z;
                    h[n] += q * f;
                    w[n] += f;
                }
            }
        }
        let point = h[0] / w[0];
        let du = (h[1] - point * w[1]) / w[0];
        let dv = (h[2] - point * w[2]) / w[0];
        let uu = (h[3] - point * w[3] - du * (2. * w[1])) / w[0];
        let uv = (h[4] - point * w[4] - du * w[2] - dv * w[1]) / w[0];
        let vv = (h[5] - point * w[5] - dv * (2. * w[2])) / w[0];
        let dv = grid.sweep.unwrap_or(dv);
        let cross = du.cross(dv);
        let norm = cross.length();
        let n = cross / norm;
        let shift = |q: Vec3| (q - n * n.dot(q)) * (self.distance / norm);
        let r = n * self.distance;
        let dr = shift(uu.cross(dv) + du.cross(uv));
        (
            SurfaceDerivs {
                point: o + point + r + grid.sweep.unwrap_or(Vec3::ZERO) * v,
                du: du + dr,
                dv: dv + shift(uv.cross(dv) + du.cross(vv)),
            },
            -r,
            -dr,
        )
    }

    /// Recover the extrusion direction, if this is an offset sweep.
    pub fn direction(&self) -> Option<Vec3> {
        self.basis.grid().sweep
    }

    /// Closest-point candidate on the actual offset. Normal projection
    /// of the basis alone would be incorrect at bounded edges.
    pub fn project(&self, q: Point3, p: &Precision) -> Result<SurfaceProjection> {
        let (ur, vr) = self.ranges();
        match &self.basis {
            Basis::Patch(s) => self.incident(s, q, p).map_or_else(
                || project::closest_on_patch(|u, v| self.eval(u, v), ur, vr, q, p),
                Ok,
            ),
            Basis::Sweep(c, d) => {
                let flat = |v: Vec3| v - *d * v.dot(*d);
                let curve = |u| {
                    let a = self.eval(u, 0.);
                    CurveDerivs {
                        point: Point3::from_vec(flat(a.point - q)),
                        d1: flat(a.du),
                    }
                };
                let u = project::closest_on_spline(curve, ur, c.knots(), Point3::ORIGIN, p)?.param;
                let v = (q - self.eval(u, 0.).point).dot(*d);
                let point = self.eval(u, v).point;
                let distance = point.distance(q);
                if !distance.is_finite() {
                    return Err(unsupported());
                }
                Ok(SurfaceProjection {
                    u,
                    v,
                    point,
                    distance,
                    kind: ProjectionKind::NumericalCandidate,
                })
            }
        }
    }
}
