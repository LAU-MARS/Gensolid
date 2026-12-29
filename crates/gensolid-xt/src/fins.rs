//! Tolerant XT edges carry a separate trimmed surface curve on each fin.
//! Keep both UV splines. Publish a spatial carrier only when each exact
//! lift stays inside the declared edge tube along the full correspondence.
//! The two splines have independent domains but share the edge fraction.

use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{BCurve, Curve};
use gensolid_math::{Interval, Point3, Sign, Vec3};
use gensolid_topo::{FinGeometry, Sense};
use parasolid_core::brep::{self as xt, BrepId, BrepModel, CurveKind as K};
use std::collections::{BTreeMap, BTreeSet};

mod lift;
mod restrict;
#[cfg(test)]
mod tests;

#[derive(Default)]
pub(crate) struct Prepared {
    auxiliary: BTreeSet<BrepId>,
    edges: BTreeMap<BrepId, Curve>,
    fins: BTreeMap<BrepId, FinGeometry>,
}

impl Prepared {
    pub(crate) fn is_auxiliary(&self, id: BrepId) -> bool {
        self.auxiliary.contains(&id)
    }
    pub(crate) fn edge_curve(&self, id: BrepId) -> Option<(Curve, Sense)> {
        self.edges
            .get(&id)
            .cloned()
            .map(|curve| (curve, Sense::Positive))
    }
    pub(crate) fn fin_geometry(&self, id: BrepId) -> Option<FinGeometry> {
        self.fins.get(&id).cloned()
    }
}

fn point(v: xt::Vector3) -> Point3 {
    Point3::new(v.x, v.y, v.z)
}
fn negative(s: xt::Sense) -> Result<bool> {
    match s {
        xt::Sense::Positive => Ok(false),
        xt::Sense::Negative => Ok(true),
        xt::Sense::Unknown => Err(Error::unimplemented("unknown XT fin curve orientation")),
    }
}

/// Supply a zero third coordinate before using the same homogeneous
/// conversion and validation as for a 3D XT spline.
fn parameter_curve(source: &xt::CurveGeometry, flip: bool, p: &Precision) -> Result<BCurve> {
    let mut data = source.clone();
    let K::Nurbs(n) = &mut data.kind else {
        return Err(Error::unimplemented("non-spline XT UV curve"));
    };
    let dim = if n.rational { 3 } else { 2 };
    if usize::from(n.vertex_dimension) != dim || negative(data.sense)? {
        return Err(Error::unimplemented(
            "unsupported reversed or non-UV fin spline",
        ));
    }
    for cv in &mut n.control_vertices {
        if cv.len() != dim {
            return Err(Error::parse("invalid XT UV control vertex dimension"));
        }
        if flip {
            cv[0] = -cv[0];
            cv[1] = -cv[1];
        }
        cv.insert(2, 0.);
    }
    n.vertex_dimension += 1;
    let Curve::BCurve(uv) = crate::import::curve(&data, p)? else {
        return Err(Error::internal("unexpected XT UV curve carrier"));
    };
    Ok(uv)
}

struct Side {
    id: BrepId,
    uv: BCurve,
    surface: BrepId,
    endpoints: [Point3; 2],
}

fn lookup<T>(table: &BTreeMap<BrepId, T>, id: BrepId) -> Result<&T> {
    table
        .get(&id)
        .ok_or_else(|| Error::parse(format!("missing XT fin reference {id}")))
}

struct Index<'a> {
    curves: BTreeMap<BrepId, &'a xt::CurveGeometry>,
    surfaces: BTreeMap<BrepId, &'a xt::SurfaceGeometry>,
    owners: BTreeMap<BrepId, BrepId>,
    points: BTreeMap<BrepId, Point3>,
    vertices: BTreeMap<BrepId, &'a xt::Vertex>,
    fins: BTreeMap<BrepId, &'a xt::HalfEdge>,
}

impl Index<'_> {
    fn side(
        &self,
        id: BrepId,
        edge: BrepId,
        prepared: &mut Prepared,
        p: &Precision,
    ) -> Result<Side> {
        let fin = lookup(&self.fins, id)?;
        if fin.edge != Some(edge) || fin.dummy {
            return Err(Error::unimplemented(
                "XT tolerant edge requires two incident face fins",
            ));
        }
        let owner = fin
            .loop_id
            .ok_or_else(|| Error::parse("missing tolerant fin loop"))?;
        let trim = lookup(
            &self.curves,
            fin.curve
                .ok_or_else(|| Error::unimplemented("missing opposite XT fin curve"))?,
        )?;
        let K::Trimmed {
            basis_curve,
            start_point,
            end_point,
            start_parameter,
            end_parameter,
        } = trim.kind
        else {
            return Err(Error::unimplemented(
                "XT tolerant fin requires a trimmed curve",
            ));
        };
        let base = lookup(&self.curves, basis_curve)?;
        let K::SurfaceParametric {
            surface,
            parameter_curve: uv_id,
            original_curve: None,
            tolerance_to_original: None,
        } = base.kind
        else {
            return Err(Error::unimplemented(
                "XT tolerant fin requires an independent PCurve",
            ));
        };
        if *lookup(&self.owners, owner)? != surface {
            return Err(Error::parse(
                "XT fin PCurve references the wrong face surface",
            ));
        }
        let reversed = negative(base.sense)?;
        let (lo, hi) = if reversed {
            (end_parameter, start_parameter)
        } else {
            (start_parameter, end_parameter)
        };
        if negative(trim.sense)?
            || (Interval::point(hi) - Interval::point(lo)).sign() != Some(Sign::Positive)
        {
            return Err(Error::unimplemented("ambiguous XT PCurve trim orientation"));
        }
        let s = lookup(&self.surfaces, surface)?;
        // The kernel reverses the cone axis (and thus its Y axis) for a
        // negative half angle. Both UV components must change sign.
        let flip = matches!(s.kind,xt::SurfaceKind::Cone{sin_half_angle,..} if sin_half_angle.is_sign_negative());
        let uv = parameter_curve(lookup(&self.curves, uv_id)?, flip, p)?;
        let mut uv = restrict::on_surface(&uv, [lo, hi], &s.kind, p)?;
        // XT trim endpoints are in fin traversal order. The kernel stores
        // the UV spline in the positive *edge* direction for either fin.
        let negative_fin = negative(fin.sense)?;
        if reversed != negative_fin {
            uv = uv.reversed()?;
        }
        let mut endpoints = [point(start_point), point(end_point)];
        if negative_fin {
            endpoints.reverse();
        }
        prepared.auxiliary.extend([trim.id, base.id, uv_id]);
        Ok(Side {
            id,
            uv,
            surface,
            endpoints,
        })
    }
}

pub(crate) fn prepare(
    model: &BrepModel,
    p: &Precision,
    sweeps: &BTreeMap<BrepId, (BrepId, Vec3)>,
) -> Result<Prepared> {
    let mut out = Prepared::default();
    if !model.half_edges.iter().any(|f| f.curve.is_some()) {
        return Ok(out);
    }
    let faces: BTreeMap<_, _> = model
        .faces
        .iter()
        .filter_map(|f| Some((f.id, f.surface?)))
        .collect();
    let index = Index {
        curves: model.curves.iter().map(|c| (c.id, c)).collect(),
        surfaces: model.surfaces.iter().map(|s| (s.id, s)).collect(),
        points: model
            .points
            .iter()
            .map(|q| (q.id, point(q.position)))
            .collect(),
        vertices: model.vertices.iter().map(|v| (v.id, v)).collect(),
        owners: model
            .loops
            .iter()
            .filter_map(|l| Some((l.id, *faces.get(&l.face)?)))
            .collect(),
        fins: model.half_edges.iter().map(|f| (f.id, f)).collect(),
    };
    let mut surfaces = BTreeMap::new();
    for edge in &model.edges {
        if !edge
            .half_edges
            .iter()
            .any(|i| index.fins.get(i).is_some_and(|f| f.curve.is_some()))
        {
            continue;
        }
        let (None, [a, b], Some(tol)) = (edge.curve, edge.half_edges.as_slice(), edge.tolerance)
        else {
            return Err(Error::unimplemented(
                "XT fin curves require a two-sided tolerant edge without a shared carrier",
            ));
        };
        if !tol.is_finite() || tol.is_sign_negative() {
            return Err(Error::parse("invalid XT tolerant edge radius"));
        }
        let mut sides = [
            index.side(*a, edge.id, &mut out, p)?,
            index.side(*b, edge.id, &mut out, p)?,
        ];
        for side in &sides {
            if let std::collections::btree_map::Entry::Vacant(v) = surfaces.entry(side.surface) {
                let original = lookup(&index.surfaces, side.surface)?;
                let s = if let Some(&(profile, d)) = sweeps.get(&side.surface) {
                    let profile = crate::import::curve(lookup(&index.curves, profile)?, p)?;
                    let axis = d
                        .normalized(p.degenerate_length())
                        .ok_or_else(|| Error::degenerate("invalid fin sweep direction"))?;
                    lift::Support::Sweep(profile, axis)
                } else if let xt::SurfaceKind::Spun { profile, .. } = original.kind {
                    // Use the exact same profile limits as the owning face.
                    // Keep only owned geometry after the temporary store dies.
                    let mut store = gensolid_geom::GeomStore::new();
                    let id = store
                        .add_curve(crate::import::curve(lookup(&index.curves, profile)?, p)?)?;
                    let surface = crate::procedural::surface(
                        original,
                        model,
                        &BTreeMap::from([(profile, id)]),
                        &mut store,
                        p,
                    )?;
                    let gensolid_geom::Surface::Spun(spin) = surface else {
                        return Err(Error::unimplemented("reparameterized XT spin support"));
                    };
                    lift::Support::Spin(
                        store.curve(spin.profile)?.clone(),
                        spin.axis_origin,
                        spin.axis_direction,
                    )
                } else {
                    lift::Support::Surface(crate::import::surface(original, p)?)
                };
                v.insert(s);
            }
        }
        // A seam vertex may occur at both ends of a full circle. Only
        // use the periodic path when one lift establishes a complete turn.
        let ring = edge.start_vertex == edge.end_vertex
            && (edge.start_vertex.is_none() || lift::has_full_circle(&sides, &surfaces, p));
        let (curve, range) = lift::align::resolve(&mut sides, &surfaces, ring, tol, p)?;
        // A point can lie anywhere on the infinite carrier and still pass
        // a projection check. Test the actual source limits as well.
        let mut limits = [edge.start_vertex, edge.end_vertex];
        if negative(lookup(&index.fins, *a)?.sense)? {
            limits.reverse();
        }
        match limits {
            [Some(_), Some(_)] => {
                for (k, vertex) in limits.into_iter().flatten().enumerate() {
                    let v = lookup(&index.vertices, vertex)?;
                    let q = *lookup(&index.points, v.point)?;
                    let radius = tol + v.tolerance.unwrap_or(p.default_local());
                    let end = curve.eval([range.lo, range.hi][k]).point;
                    if !q.is_finite()
                        || !end.is_finite()
                        || q.distance(end) > radius
                        || sides
                            .iter()
                            .any(|fin| fin.endpoints[k].distance(q) > radius)
                    {
                        return Err(Error::unimplemented("XT fin trim misses its vertex ball"));
                    }
                }
            }
            [None, None] if range.periodic => {}
            _ => return Err(Error::unimplemented("incomplete XT tolerant ring edge")),
        }
        for side in sides {
            if out
                .fins
                .insert(
                    side.id,
                    FinGeometry {
                        pcurve: side.uv,
                        edge_range: range,
                    },
                )
                .is_some()
            {
                return Err(Error::parse("repeated XT tolerant fin"));
            }
        }
        out.edges.insert(edge.id, curve);
    }
    if model
        .half_edges
        .iter()
        .any(|f| f.curve.is_some() && !out.fins.contains_key(&f.id))
        || model
            .edges
            .iter()
            .any(|e| e.curve.is_some_and(|id| out.is_auxiliary(id)))
    {
        return Err(Error::unimplemented(
            "unaccounted or multiply owned XT fin geometry",
        ));
    }
    Ok(out)
}
