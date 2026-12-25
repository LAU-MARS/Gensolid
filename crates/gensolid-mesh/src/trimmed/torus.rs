//! Bands bounded by two meridian circles of a ring torus. The section
//! parameter v winds once, while u runs between the two trimming circles.

use super::swept::{conic_basis, iv, norm};
use super::{
    DiscretizedEdge, Tessellation, project_uv_analytic, stitch_periodic_rings,
    surface_second_deriv_bounds, taylor_patch_bound,
};
use gensolid_core::{Error, ErrorCode, Result, effective_tolerance};
use gensolid_geom::{Curve, ParamRange, Surface, Torus};
use gensolid_math::{Interval, Point2, Point3, Sign, predicates::orient2d};
use gensolid_topo::{EdgeId, FaceId, Model, Sense};
use std::collections::BTreeMap;
use std::f64::consts::TAU;

fn residual(t: &Torus, u: f64, v: f64, point: Point3) -> Result<f64> {
    let (su, cu) = conic_basis(u)?;
    let (sv, cv) = conic_basis(v)?;
    let (major, minor) = t.radii();
    let rho = Interval::point(major) + Interval::point(minor) * cv;
    let f = t.frame();
    let (origin, x, y, z) = (iv(f.origin().to_vec()), iv(f.x()), iv(f.y()), iv(f.z()));
    let target = iv(point.to_vec());
    Ok(norm(std::array::from_fn(|i| {
        origin[i] + rho * (x[i] * cu + y[i] * su) + Interval::point(minor) * sv * z[i] - target[i]
    })))
}

struct Meridian {
    ids: Vec<usize>,
    u: f64,
    v: f64,
    direction: Sign,
    tolerance: f64,
}

pub(super) fn band(
    model: &Model,
    face_id: FaceId,
    surface: &Surface,
    out: bool,
    chord: f64,
    edges: &BTreeMap<EdgeId, DiscretizedEdge>,
    mesh: &mut Tessellation,
) -> Result<bool> {
    let Surface::Torus(t) = surface else {
        return Ok(false);
    };
    let face = model.face(face_id)?;
    if face.loops.len() != 2 {
        return Ok(false);
    }
    let p = model.precision();
    let (major, minor) = t.radii();
    let mut rows = Vec::new();
    for &lid in &face.loops {
        let [fid] = model.loop_(lid)?.fins[..] else {
            return Ok(false);
        };
        let fin = model.fin(fid)?;
        let edge = model.edge(fin.edge)?;
        let Some(cid) = edge.curve else {
            return Ok(false);
        };
        let Curve::Circle(c) = model.geom().curve(cid)? else {
            return Ok(false);
        };
        let Some(DiscretizedEdge::Ring { verts, .. }) = edges.get(&fin.edge) else {
            return Ok(false);
        };
        let center = t.frame().to_local(c.frame().origin());
        let tolerance = effective_tolerance(edge.tolerance, p);
        // The section's centre lies on the torus spine. Rings about the
        // symmetry axis are handled by the ordinary periodic band code.
        if center.z.abs() > tolerance
            || (center.x.hypot(center.y) - major).abs() > tolerance
            || (c.radius() - minor).abs() > tolerance
            || verts.len() < 3
        {
            return Ok(false);
        }
        let mut ids = verts.clone();
        if (fin.sense == Sense::Positive) != out {
            ids[1..].reverse();
        }
        let section = |i: usize| {
            let q = t.frame().to_local(mesh.vertices[i]);
            Point2::new(q.x.hypot(q.y) - major, q.z)
        };
        let direction = orient2d(Point2::new(0., 0.), section(ids[0]), section(ids[1]))
            .ok_or_else(|| Error::degenerate("invalid meridian orientation"))?;
        let v = project_uv_analytic(surface, mesh.vertices[ids[0]], None)?.y;
        rows.push(Meridian {
            ids,
            u: center.y.atan2(center.x),
            v,
            direction,
            tolerance,
        });
    }
    let [left, mut right]: [Meridian; 2] = rows
        .try_into()
        .map_err(|_| Error::internal("missing torus section"))?;
    let n = left.ids.len();
    if n != right.ids.len() {
        return Err(Error::unsupported("incompatible torus meridian counts"));
    }
    let vs = match (left.direction, right.direction) {
        (Sign::Positive, Sign::Negative) => 1.0,
        (Sign::Negative, Sign::Positive) => -1.0,
        _ => return Err(Error::degenerate("non-opposite torus meridians")),
    };
    let us = if (face.sense == Sense::Positive) == out {
        -vs
    } else {
        vs
    };
    let span = ((right.u - left.u) * us).rem_euclid(TAU);
    if (Interval::point(span) - Interval::point(p.angular())).sign() != Some(Sign::Positive) {
        return Err(Error::degenerate("empty torus band"));
    }
    right.ids.reverse();
    let target = t.eval(right.u, left.v).point;
    let distance = |i: usize| mesh.vertices[right.ids[i]].distance(target);
    let shift = (0..n)
        .min_by(|&a, &b| distance(a).total_cmp(&distance(b)))
        .ok_or_else(|| Error::degenerate("empty torus meridian"))?;
    right.ids.rotate_left(shift);
    let v = |i: usize| left.v + vs * TAU * (i as f64 / n as f64);
    let h = surface_second_deriv_bounds(surface, ParamRange::FULL_TURN, ParamRange::FULL_TURN)?;
    let dv = (0..n)
        .map(|k| (v(k + 1) - v(k)).abs().next_up())
        .fold(0.0, f64::max);
    let mut count = 1usize;
    let budget = chord * 0.75;
    if taylor_patch_bound(h, 0., dv) > budget {
        return Err(Error::unsupported(
            "meridian samples exceed requested chord budget",
        ));
    }
    while taylor_patch_bound(h, (span / count as f64).next_up(), dv) > budget {
        count *= 2;
        if count.saturating_mul(n) > 1_000_000 {
            return Err(Error::new(
                ErrorCode::CapacityExceeded,
                "torus strip mesh budget exceeded",
            ));
        }
    }
    // Test every original trim sample against the proposed common v grid.
    // A phase offset cannot be discarded even if both rings have equal size.
    let mut roundoff = 0.0_f64;
    for (row, u) in [(&left, left.u), (&right, left.u + us * span)] {
        for k in 0..=n {
            let e = residual(t, u, v(k), mesh.vertices[row.ids[k % n]])?;
            if !e.is_finite() || e > row.tolerance {
                return Err(Error::unsupported(
                    "torus meridians do not share a section grid",
                ));
            }
            roundoff = roundoff.max(e);
        }
    }
    let mut prev = left.ids;
    let mut prior = left.u;
    for j in 1..=count {
        let u = left.u + us * span * (j as f64 / count as f64);
        let mut ring = Vec::with_capacity(n);
        if j == count {
            ring = right.ids.clone();
        } else {
            for k in 0..n {
                let q = t.eval(u, v(k)).point;
                let e = residual(t, u, v(k), q)?;
                if !e.is_finite() {
                    return Err(Error::degenerate("unbounded torus evaluation"));
                }
                roundoff = roundoff.max(e);
                ring.push(mesh.vertices.len());
                mesh.vertices.push(q);
            }
            roundoff = roundoff.max(residual(t, u, v(n), mesh.vertices[ring[0]])?);
        }
        stitch_periodic_rings(&prev, &ring, &mut mesh.triangles);
        mesh.interpolation_bound =
            mesh.interpolation_bound
                .max(taylor_patch_bound(h, (u - prior).abs().next_up(), dv));
        prev = ring;
        prior = u;
    }
    mesh.vertex_roundoff_bound = mesh.vertex_roundoff_bound.max(roundoff);
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::body_tessellate;
    use gensolid_core::{Precision, Tolerance};
    use gensolid_geom::{BCurve, Circle, Curve, Plane};
    use gensolid_math::{Frame, Vec3};
    use gensolid_modeling::body_create_solid_cylinder;
    use gensolid_topo::FinGeometry;
    use std::f64::consts::{FRAC_PI_2, PI};

    #[test]
    fn quarter_bend_preserves_both_ring_edges_and_the_short_sweep() -> Result<()> {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);
        let (major, minor) = (3., 1.);
        // A bent pipe and a cylinder have identical incidence. Use the two
        // circular caps, replacing all carriers and pcurves before checking.
        let body = body_create_solid_cylinder(&mut model, minor, 1., &Frame::WORLD)?;
        let start = Frame::new(Point3::new(major, 0., 0.), Vec3::Y, Vec3::X, &p)?;
        let end = Frame::new(Point3::new(0., major, 0.), -Vec3::X, Vec3::Y, &p)?;
        for face in model.body_faces(body)? {
            let f = model.face(face)?.clone();
            if f.loops.len() == 2 {
                let mut raw = model.raw();
                let torus = raw.geom_mut().add_surface(Surface::Torus(Torus::new(
                    Frame::WORLD,
                    major,
                    minor,
                    &p,
                )?))?;
                raw.face_mut(face)?.surface = Some(torus);
                for lid in f.loops {
                    let fid = model.loop_(lid)?.fins[0];
                    let fin = model.fin(fid)?.clone();
                    let (frame, u) = if fin.sense == Sense::Positive {
                        (start, 0.)
                    } else {
                        (end, FRAC_PI_2)
                    };
                    let mut raw = model.raw();
                    let circle = raw
                        .geom_mut()
                        .add_curve(Curve::Circle(Circle::new(frame, minor, &p)?))?;
                    raw.edge_mut(fin.edge)?.curve = Some(circle);
                    raw.set_fin_geometry(
                        fid,
                        FinGeometry {
                            edge_range: ParamRange::FULL_TURN,
                            pcurve: BCurve::new(
                                1,
                                vec![0., 0., 1., 1.],
                                vec![Point3::new(u, 0., 0.), Point3::new(u, -TAU, 0.)],
                                None,
                            )?,
                        },
                    )?;
                }
            } else {
                let frame = if f.sense == Sense::Negative {
                    start
                } else {
                    end
                };
                let mut raw = model.raw();
                let cap = raw
                    .geom_mut()
                    .add_surface(Surface::Plane(Plane::new(frame)))?;
                raw.face_mut(face)?.surface = Some(cap);
            }
        }
        let chord = Tolerance::new(minor / 32., &p)?;
        let mesh = body_tessellate(&model, body, chord)?;
        assert!(mesh.deviation_bound() <= chord.value());
        let mut directed = std::collections::BTreeSet::new();
        let mut volume = 0.;
        for &[a, b, c] in &mesh.triangles {
            for edge in [(a, b), (b, c), (c, a)] {
                assert!(directed.insert(edge));
            }
            let [a, b, c] = [a, b, c].map(|i| mesh.vertices[i].to_vec());
            volume += a.dot(b.cross(c)) / 6.;
        }
        assert!(directed.iter().all(|&(a, b)| directed.contains(&(b, a))));
        let exact = PI * minor * minor * major * FRAC_PI_2;
        assert!((volume - exact).abs() <= exact * chord.value() / minor);
        Ok(())
    }
}
