//! Checked analytic solid primitives, generalized revolution, RMF sweep, smooth loft,
//! and general plane-splitting of trimmed/holed B-rep faces.

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, TAU};

use gensolid_core::{Error, Precision, Result, Tolerance};
use gensolid_geom::{
    BCurve, Circle, Cone, Curve, Cylinder, IntersectionSet, Line, ParamRange, Plane, Sphere,
    Surface, Torus, circle_to_bcurve, rust_surface,
};
use gensolid_math::{Frame, Interval, Point2, Point3, Sign, Vec3, predicates::orient2d};
use gensolid_topo::{
    Body, BodyId, BodyKind, Edge, EdgeId, Face, FaceId, Fin, FinGeometry, Loop, Model, Region,
    Sense, Shell,
};

use crate::{
    body_check_complete,
    boundary::{self, BoundaryEdge, BoundaryFace},
};

fn validate_positive(value: f64, p: &Precision, name: &str) -> Result<()> {
    if !value.is_finite()
        || (Interval::point(value) - Interval::point(p.linear())).sign() != Some(Sign::Positive)
    {
        return Err(Error::degenerate(format!(
            "{name} must exceed linear precision"
        )));
    }
    Ok(())
}

fn validate_coords_in_box(pt: Point3, p: &Precision) -> Result<()> {
    let half = p.size() * 0.5;
    if !pt.is_finite() || [pt.x, pt.y, pt.z].into_iter().any(|c| c.abs() > half) {
        return Err(Error::invalid_argument(
            "primitive geometry exceeds session size box",
        ));
    }
    Ok(())
}

fn create_two_region_shells(
    raw: &mut gensolid_topo::RawEditor<'_>,
) -> Result<(BodyId, gensolid_topo::ShellId, gensolid_topo::ShellId)> {
    let body = raw.insert_body(Body {
        kind: BodyKind::Solid,
        regions: Vec::new(),
    })?;
    let void_reg = raw.insert_region(Region {
        body,
        solid: false,
        shells: Vec::new(),
    })?;
    let solid_reg = raw.insert_region(Region {
        body,
        solid: true,
        shells: Vec::new(),
    })?;
    raw.body_mut(body)?.regions = vec![void_reg, solid_reg];
    let void_shell = raw.insert_shell(Shell {
        region: void_reg,
        faces: Vec::new(),
        wire_edges: Vec::new(),
        acorn_vertices: Vec::new(),
    })?;
    let solid_shell = raw.insert_shell(Shell {
        region: solid_reg,
        faces: Vec::new(),
        wire_edges: Vec::new(),
        acorn_vertices: Vec::new(),
    })?;
    raw.region_mut(void_reg)?.shells.push(void_shell);
    raw.region_mut(solid_reg)?.shells.push(solid_shell);
    Ok((body, void_shell, solid_shell))
}

/// Create a checked solid right circular cylinder of `radius` and `height` along `+frame.z()`
/// from `z = 0` to `z = height`.
pub fn body_create_solid_cylinder(
    model: &mut Model,
    radius: f64,
    height: f64,
    frame: &Frame,
) -> Result<BodyId> {
    let p = *model.precision();
    validate_positive(radius, &p, "cylinder radius")?;
    validate_positive(height, &p, "cylinder height")?;
    let top_origin = frame.origin() + frame.z() * height;
    validate_coords_in_box(frame.origin() - frame.x() * radius - frame.y() * radius, &p)?;
    validate_coords_in_box(top_origin + frame.x() * radius + frame.y() * radius, &p)?;

    let cyl = Surface::Cylinder(Cylinder::new(*frame, radius, &p)?);
    let bot_plane = Surface::Plane(Plane::new(*frame));
    let top_frame = Frame::new(top_origin, frame.z(), frame.x(), &p)?;
    let top_plane = Surface::Plane(Plane::new(top_frame));

    let bot_circle = Curve::Circle(Circle::new(*frame, radius, &p)?);
    let top_circle = Curve::Circle(Circle::new(top_frame, radius, &p)?);

    let uv_bot = boundary::line(Point3::new(0.0, 0.0, 0.0), Point3::new(TAU, 0.0, 0.0))?;
    let uv_top = boundary::line(Point3::new(0.0, height, 0.0), Point3::new(TAU, height, 0.0))?;

    model.transaction(|m| {
        let mut raw = m.raw();
        let (body, front, back) = create_two_region_shells(&mut raw)?;

        let s_cyl = raw.geom_mut().add_surface(cyl)?;
        let s_bot = raw.geom_mut().add_surface(bot_plane)?;
        let s_top = raw.geom_mut().add_surface(top_plane)?;
        let c_bot = raw.geom_mut().add_curve(bot_circle)?;
        let c_top = raw.geom_mut().add_curve(top_circle)?;

        let e_bot = raw.insert_edge(Edge {
            fins: Vec::new(),
            start: None,
            end: None,
            curve: Some(c_bot),
            tolerance: None,
        })?;
        let e_top = raw.insert_edge(Edge {
            fins: Vec::new(),
            start: None,
            end: None,
            curve: Some(c_top),
            tolerance: None,
        })?;

        // Cylindrical lateral face: bottom ring Positive, top ring Negative.
        let f_cyl = raw.insert_face(Face {
            front: Some(front),
            back: Some(back),
            loops: Vec::new(),
            surface: Some(s_cyl),
            sense: Sense::Positive,
        })?;
        let lp_cyl_bot = raw.insert_loop(Loop {
            face: f_cyl,
            fins: Vec::new(),
        })?;
        let lp_cyl_top = raw.insert_loop(Loop {
            face: f_cyl,
            fins: Vec::new(),
        })?;
        let fin_cyl_bot = raw.insert_fin(Fin {
            owner: lp_cyl_bot,
            edge: e_bot,
            sense: Sense::Positive,
        })?;
        let fin_cyl_top = raw.insert_fin(Fin {
            owner: lp_cyl_top,
            edge: e_top,
            sense: Sense::Negative,
        })?;
        raw.loop_mut(lp_cyl_bot)?.fins.push(fin_cyl_bot);
        raw.loop_mut(lp_cyl_top)?.fins.push(fin_cyl_top);
        raw.face_mut(f_cyl)?.loops = vec![lp_cyl_bot, lp_cyl_top];
        raw.set_fin_geometry(
            fin_cyl_bot,
            FinGeometry {
                pcurve: uv_bot,
                edge_range: ParamRange::FULL_TURN,
            },
        )?;
        raw.set_fin_geometry(
            fin_cyl_top,
            FinGeometry {
                pcurve: uv_top,
                edge_range: ParamRange::FULL_TURN,
            },
        )?;

        // Bottom planar cap: face normal -z (`Sense::Negative`), fin `Sense::Negative`.
        let f_bot = raw.insert_face(Face {
            front: Some(front),
            back: Some(back),
            loops: Vec::new(),
            surface: Some(s_bot),
            sense: Sense::Negative,
        })?;
        let lp_bot = raw.insert_loop(Loop {
            face: f_bot,
            fins: Vec::new(),
        })?;
        let fin_bot = raw.insert_fin(Fin {
            owner: lp_bot,
            edge: e_bot,
            sense: Sense::Negative,
        })?;
        raw.loop_mut(lp_bot)?.fins.push(fin_bot);
        raw.face_mut(f_bot)?.loops.push(lp_bot);

        // Top planar cap: face normal +z (`Sense::Positive`), fin `Sense::Positive`.
        let f_top = raw.insert_face(Face {
            front: Some(front),
            back: Some(back),
            loops: Vec::new(),
            surface: Some(s_top),
            sense: Sense::Positive,
        })?;
        let lp_top = raw.insert_loop(Loop {
            face: f_top,
            fins: Vec::new(),
        })?;
        let fin_top = raw.insert_fin(Fin {
            owner: lp_top,
            edge: e_top,
            sense: Sense::Positive,
        })?;
        raw.loop_mut(lp_top)?.fins.push(fin_top);
        raw.face_mut(f_top)?.loops.push(lp_top);

        raw.edge_mut(e_bot)?.fins = vec![fin_cyl_bot, fin_bot];
        raw.edge_mut(e_top)?.fins = vec![fin_cyl_top, fin_top];
        raw.shell_mut(front)?.faces = vec![f_cyl, f_bot, f_top];
        raw.shell_mut(back)?.faces = vec![f_cyl, f_bot, f_top];

        body_check_complete(m, body)?;
        Ok(body)
    })
}

/// Create a checked solid cone or frustum from `z = 0` (`bottom_radius`) to `z = height`
/// (`top_radius`). One radius may be zero (pointed cone); equal positive radii delegate to
/// [`body_create_solid_cylinder`].
pub fn body_create_solid_cone(
    model: &mut Model,
    bottom_radius: f64,
    top_radius: f64,
    height: f64,
    frame: &Frame,
) -> Result<BodyId> {
    let p = *model.precision();
    validate_positive(height, &p, "cone height")?;
    if !bottom_radius.is_finite()
        || !top_radius.is_finite()
        || bottom_radius < 0.0
        || top_radius < 0.0
    {
        return Err(Error::invalid_argument(
            "cone radii must be finite and non-negative",
        ));
    }
    let r_max = bottom_radius.max(top_radius);
    validate_positive(r_max, &p, "cone maximum radius")?;
    if bottom_radius > 0.0 && bottom_radius <= p.linear() {
        return Err(Error::degenerate(
            "nonzero bottom radius is below linear precision",
        ));
    }
    if top_radius > 0.0 && top_radius <= p.linear() {
        return Err(Error::degenerate(
            "nonzero top radius is below linear precision",
        ));
    }
    if (bottom_radius - top_radius).abs() <= p.linear() {
        return body_create_solid_cylinder(
            model,
            0.5 * (bottom_radius + top_radius),
            height,
            frame,
        );
    }

    let top_origin = frame.origin() + frame.z() * height;
    validate_coords_in_box(frame.origin() - frame.x() * r_max - frame.y() * r_max, &p)?;
    validate_coords_in_box(top_origin + frame.x() * r_max + frame.y() * r_max, &p)?;

    let growing_up = top_radius > bottom_radius;
    let (cone_frame, r0, dr, v_bot, v_top) = if growing_up {
        (
            *frame,
            bottom_radius,
            top_radius - bottom_radius,
            0.0,
            height,
        )
    } else {
        (
            Frame::new(top_origin, -frame.z(), frame.x(), &p)?,
            top_radius,
            bottom_radius - top_radius,
            height,
            0.0,
        )
    };
    let semi_angle = dr.atan2(height);
    let cone_surf = Surface::Cone(Cone::new(cone_frame, r0, semi_angle, &p)?);
    let top_frame = Frame::new(top_origin, frame.z(), frame.x(), &p)?;

    model.transaction(|m| {
        let mut raw = m.raw();
        let (body, front, back) = create_two_region_shells(&mut raw)?;
        let s_cone = raw.geom_mut().add_surface(cone_surf)?;
        let f_cone = raw.insert_face(Face {
            front: Some(front),
            back: Some(back),
            loops: Vec::new(),
            surface: Some(s_cone),
            sense: Sense::Positive,
        })?;
        let mut shell_faces = vec![f_cone];

        if bottom_radius > 0.0 {
            let s_bot = raw
                .geom_mut()
                .add_surface(Surface::Plane(Plane::new(*frame)))?;
            let c_bot =
                raw.geom_mut()
                    .add_curve(Curve::Circle(Circle::new(*frame, bottom_radius, &p)?))?;
            let e_bot = raw.insert_edge(Edge {
                fins: Vec::new(),
                start: None,
                end: None,
                curve: Some(c_bot),
                tolerance: None,
            })?;

            let lp_cone_bot = raw.insert_loop(Loop {
                face: f_cone,
                fins: Vec::new(),
            })?;
            let fin_cone_bot = raw.insert_fin(Fin {
                owner: lp_cone_bot,
                edge: e_bot,
                sense: Sense::Positive,
            })?;
            raw.loop_mut(lp_cone_bot)?.fins.push(fin_cone_bot);
            raw.face_mut(f_cone)?.loops.push(lp_cone_bot);
            let uv_bot = if growing_up {
                boundary::line(Point3::new(0.0, v_bot, 0.0), Point3::new(TAU, v_bot, 0.0))?
            } else {
                boundary::line(Point3::new(TAU, v_bot, 0.0), Point3::new(0.0, v_bot, 0.0))?
            };
            raw.set_fin_geometry(
                fin_cone_bot,
                FinGeometry {
                    pcurve: uv_bot,
                    edge_range: ParamRange::FULL_TURN,
                },
            )?;

            let f_bot = raw.insert_face(Face {
                front: Some(front),
                back: Some(back),
                loops: Vec::new(),
                surface: Some(s_bot),
                sense: Sense::Negative,
            })?;
            let lp_bot = raw.insert_loop(Loop {
                face: f_bot,
                fins: Vec::new(),
            })?;
            let fin_bot = raw.insert_fin(Fin {
                owner: lp_bot,
                edge: e_bot,
                sense: Sense::Negative,
            })?;
            raw.loop_mut(lp_bot)?.fins.push(fin_bot);
            raw.face_mut(f_bot)?.loops.push(lp_bot);
            raw.edge_mut(e_bot)?.fins = vec![fin_cone_bot, fin_bot];
            shell_faces.push(f_bot);
        }

        if top_radius > 0.0 {
            let s_top = raw
                .geom_mut()
                .add_surface(Surface::Plane(Plane::new(top_frame)))?;
            let c_top = raw
                .geom_mut()
                .add_curve(Curve::Circle(Circle::new(top_frame, top_radius, &p)?))?;
            let e_top = raw.insert_edge(Edge {
                fins: Vec::new(),
                start: None,
                end: None,
                curve: Some(c_top),
                tolerance: None,
            })?;

            let lp_cone_top = raw.insert_loop(Loop {
                face: f_cone,
                fins: Vec::new(),
            })?;
            let fin_cone_top = raw.insert_fin(Fin {
                owner: lp_cone_top,
                edge: e_top,
                sense: Sense::Negative,
            })?;
            raw.loop_mut(lp_cone_top)?.fins.push(fin_cone_top);
            raw.face_mut(f_cone)?.loops.push(lp_cone_top);
            let uv_top = if growing_up {
                boundary::line(Point3::new(0.0, v_top, 0.0), Point3::new(TAU, v_top, 0.0))?
            } else {
                boundary::line(Point3::new(TAU, v_top, 0.0), Point3::new(0.0, v_top, 0.0))?
            };
            raw.set_fin_geometry(
                fin_cone_top,
                FinGeometry {
                    pcurve: uv_top,
                    edge_range: ParamRange::FULL_TURN,
                },
            )?;

            let f_top = raw.insert_face(Face {
                front: Some(front),
                back: Some(back),
                loops: Vec::new(),
                surface: Some(s_top),
                sense: Sense::Positive,
            })?;
            let lp_top = raw.insert_loop(Loop {
                face: f_top,
                fins: Vec::new(),
            })?;
            let fin_top = raw.insert_fin(Fin {
                owner: lp_top,
                edge: e_top,
                sense: Sense::Positive,
            })?;
            raw.loop_mut(lp_top)?.fins.push(fin_top);
            raw.face_mut(f_top)?.loops.push(lp_top);
            raw.edge_mut(e_top)?.fins = vec![fin_cone_top, fin_top];
            shell_faces.push(f_top);
        }

        raw.shell_mut(front)?.faces = shell_faces.clone();
        raw.shell_mut(back)?.faces = shell_faces;
        body_check_complete(m, body)?;
        Ok(body)
    })
}

/// Create a checked solid sphere centred at `frame.origin()`.
pub fn body_create_solid_sphere(model: &mut Model, radius: f64, frame: &Frame) -> Result<BodyId> {
    let p = *model.precision();
    validate_positive(radius, &p, "sphere radius")?;
    validate_coords_in_box(frame.origin() + Vec3::new(radius, radius, radius), &p)?;
    validate_coords_in_box(frame.origin() - Vec3::new(radius, radius, radius), &p)?;
    let sphere = Surface::Sphere(Sphere::new(*frame, radius, &p)?);
    model.transaction(|m| {
        let mut raw = m.raw();
        let (body, front, back) = create_two_region_shells(&mut raw)?;
        let sid = raw.geom_mut().add_surface(sphere)?;
        let fid = raw.insert_face(Face {
            front: Some(front),
            back: Some(back),
            loops: Vec::new(),
            surface: Some(sid),
            sense: Sense::Positive,
        })?;
        raw.shell_mut(front)?.faces = vec![fid];
        raw.shell_mut(back)?.faces = vec![fid];
        body_check_complete(m, body)?;
        Ok(body)
    })
}

/// Create a checked solid ring torus (`major_radius > minor_radius`) centred at `frame.origin()`.
pub fn body_create_solid_torus(
    model: &mut Model,
    major_radius: f64,
    minor_radius: f64,
    frame: &Frame,
) -> Result<BodyId> {
    let p = *model.precision();
    let torus = Torus::new(*frame, major_radius, minor_radius, &p)?;
    let outer = major_radius + minor_radius;
    validate_coords_in_box(frame.origin() + Vec3::new(outer, outer, outer), &p)?;
    validate_coords_in_box(frame.origin() - Vec3::new(outer, outer, outer), &p)?;
    model.transaction(|m| {
        let mut raw = m.raw();
        let (body, front, back) = create_two_region_shells(&mut raw)?;
        let sid = raw.geom_mut().add_surface(Surface::Torus(torus))?;
        let fid = raw.insert_face(Face {
            front: Some(front),
            back: Some(back),
            loops: Vec::new(),
            surface: Some(sid),
            sense: Sense::Positive,
        })?;
        raw.shell_mut(front)?.faces = vec![fid];
        raw.shell_mut(back)?.faces = vec![fid];
        body_check_complete(m, body)?;
        Ok(body)
    })
}

fn ensure_simple_ccw_profile(profile: &[Point2], p: &Precision) -> Result<Vec<Point2>> {
    if profile.len() < 3 || profile.len() > 256 {
        return Err(Error::invalid_argument("profile requires 3..=256 vertices"));
    }
    for (i, &a) in profile.iter().enumerate() {
        let b = profile[(i + 1) % profile.len()];
        if !(a.x.is_finite() && a.y.is_finite()) || (b.x - a.x).hypot(b.y - a.y) <= p.linear() {
            return Err(Error::degenerate(
                "profile has degenerate or non-finite edge",
            ));
        }
    }
    let dot2 = |u: Point2, v: Point2, o: Point2| -> f64 {
        (u.x - o.x) * (v.x - o.x) + (u.y - o.y) * (v.y - o.y)
    };
    // Check non-self-intersection using exact `orient2d`
    let n = profile.len();
    for i in 0..n {
        let a = profile[i];
        let b = profile[(i + 1) % n];
        for j in i + 1..n {
            if j == i + 1 || (i == 0 && j + 1 == n) {
                continue;
            }
            let c = profile[j];
            let d = profile[(j + 1) % n];
            let s1 = orient2d(a, b, c).ok_or_else(|| Error::degenerate("nonfinite profile"))?;
            let s2 = orient2d(a, b, d).ok_or_else(|| Error::degenerate("nonfinite profile"))?;
            let s3 = orient2d(c, d, a).ok_or_else(|| Error::degenerate("nonfinite profile"))?;
            let s4 = orient2d(c, d, b).ok_or_else(|| Error::degenerate("nonfinite profile"))?;
            let opp = |x: Sign, y: Sign| {
                matches!(
                    (x, y),
                    (Sign::Positive, Sign::Negative) | (Sign::Negative, Sign::Positive)
                )
            };
            if opp(s1, s2) && opp(s3, s4) {
                return Err(Error::invalid_argument("profile is self-intersecting"));
            }
            if s1 == Sign::Zero && dot2(a, b, c) <= p.linear() * p.linear() {
                return Err(Error::invalid_argument(
                    "profile vertex touches nonadjacent edge",
                ));
            }
            if s2 == Sign::Zero && dot2(a, b, d) <= p.linear() * p.linear() {
                return Err(Error::invalid_argument(
                    "profile vertex touches nonadjacent edge",
                ));
            }
        }
    }
    let mut area2 = Interval::point(0.0);
    for i in 0..n {
        let a = profile[i];
        let b = profile[(i + 1) % n];
        area2 = area2
            + (Interval::point(a.x) * Interval::point(b.y)
                - Interval::point(b.x) * Interval::point(a.y));
    }
    let mut pts = profile.to_vec();
    match (area2.sqr() - Interval::point(p.linear()).sqr().sqr()).sign() {
        Some(Sign::Positive) => {}
        _ => return Err(Error::degenerate("profile enclosed area is degenerate")),
    }
    if area2.sign() == Some(Sign::Negative) {
        pts.reverse();
    }
    Ok(pts)
}

/// Revolve a general simple meridian polygon `(r, z)` (supporting concave profiles and
/// on-axis vertices `r == 0`, provided interior of solid has `r > 0`) about `frame.z()` by
/// `angle` in `(0, TAU]`.
pub fn body_create_solid_revolution_general(
    model: &mut Model,
    profile: &[Point2],
    angle: f64,
    frame: &Frame,
) -> Result<BodyId> {
    let p = *model.precision();
    if !angle.is_finite() || angle <= p.angular() || angle > TAU + p.angular() {
        return Err(Error::invalid_argument(
            "revolution angle must lie in (angular_precision, 2π]",
        ));
    }
    let full_turn = (angle - TAU).abs() <= p.angular();
    let eff_angle = if full_turn { TAU } else { angle };
    let pts = ensure_simple_ccw_profile(profile, &p)?;

    // Check `r >= 0`, snap `r <= p.linear()` to `0.0` only if within solver tolerance, reject negative `r`.
    let mut rz = Vec::with_capacity(pts.len());
    let mut max_r = 0.0_f64;
    for pt in &pts {
        if pt.x < -p.solver() {
            return Err(Error::invalid_argument(
                "meridian profile crosses rotation axis (r < 0)",
            ));
        }
        let r = if pt.x.abs() <= p.linear() { 0.0 } else { pt.x };
        max_r = max_r.max(r);
        rz.push(Point2::new(r, pt.y));
    }
    validate_positive(max_r, &p, "revolution maximum radius")?;

    // Fast path: if strictly off-axis (`r > p.linear()` for all vertices) and convex, `make_revolution` works;
    // here we handle general concave & on-axis profiles uniformly!
    let n = rz.len();
    // Reject more than one contiguous chain on the axis `r == 0` (which would pinch the solid).
    let on_axis: Vec<bool> = rz.iter().map(|q| q.x == 0.0).collect();
    let transitions = (0..n)
        .filter(|&i| on_axis[i] != on_axis[(i + 1) % n])
        .count();
    if transitions > 2 {
        return Err(Error::invalid_argument(
            "on-axis vertices would pinch revolved solid into non-manifold contact",
        ));
    }

    if full_turn {
        // Full 360° revolution using exact analytic surfaces (`Plane`, `Cylinder`, `Cone`) and `Circle` ring edges!
        model.transaction(|m| {
            let mut raw = m.raw();
            let (body, front, back) = create_two_region_shells(&mut raw)?;

            // Each off-axis vertex `i` (`r_i > 0`) generates one horizontal `Circle` ring edge!
            let mut ring_edges: Vec<Option<EdgeId>> = vec![None; n];
            for i in 0..n {
                if rz[i].x > 0.0 {
                    let c_frame = Frame::new(
                        frame.origin() + frame.z() * rz[i].y,
                        frame.z(),
                        frame.x(),
                        &p,
                    )?;
                    let cid = raw
                        .geom_mut()
                        .add_curve(Curve::Circle(Circle::new(c_frame, rz[i].x, &p)?))?;
                    let eid = raw.insert_edge(Edge {
                        fins: Vec::new(),
                        start: None,
                        end: None,
                        curve: Some(cid),
                        tolerance: None,
                    })?;
                    ring_edges[i] = Some(eid);
                }
            }

            let mut shell_faces = Vec::new();
            for i in 0..n {
                let a = rz[i];
                let b = rz[(i + 1) % n];
                if a.x == 0.0 && b.x == 0.0 {
                    // Segment lies on the rotation axis: zero-area degenerate seam, contributes no face!
                    continue;
                }
                // Outward normal in meridian `(r, z)` plane for CCW loop `(a -> b)`:
                // `dr = b.x - a.x`, `dz = b.y - a.y` -> outward 2D normal is `(dz, -dr)`!
                let dr = b.x - a.x;
                let dz = b.y - a.y;

                if dz.abs() <= p.linear() {
                    // Horizontal planar disk or annulus at `z = a.y`!
                    // Outward normal has `z` component `-dr.signum() * frame.z()`:
                    // if `dr > 0` (`a.x < b.x`), outward is `-z` (`Sense::Negative`);
                    // if `dr < 0` (`a.x > b.x`), outward is `+z` (`Sense::Positive`).
                    let p_frame =
                        Frame::new(frame.origin() + frame.z() * a.y, frame.z(), frame.x(), &p)?;
                    let sid = raw
                        .geom_mut()
                        .add_surface(Surface::Plane(Plane::new(p_frame)))?;
                    let f_sense = if dr > 0.0 {
                        Sense::Negative
                    } else {
                        Sense::Positive
                    };
                    let fid = raw.insert_face(Face {
                        front: Some(front),
                        back: Some(back),
                        loops: Vec::new(),
                        surface: Some(sid),
                        sense: f_sense,
                    })?;
                    // At `a` (if `a.x > 0`): when `dr > 0`, `a` is inner radius -> clockwise around `-z` = `Positive` on `+z` circle!
                    // Check: face normal is `-z`; material is `r in [a.x, b.x]`.
                    // At outer radius `b.x`: CCW around `-z` has material `r < b.x` on left -> `Sense::Negative`!
                    // At inner radius `a.x`: CW around `-z` has material `r > a.x` on left -> `Sense::Positive`!
                    // When `dr < 0` (`a.x > b.x`, face normal `+z`):
                    // At outer radius `a.x`: CCW around `+z` -> `Sense::Positive`!
                    // At inner radius `b.x`: CW around `+z` -> `Sense::Negative`!
                    // Notice in BOTH cases: at `i` (`a`), fin sense is `Sense::Positive`; at `i+1` (`b`), fin sense is `Sense::Negative`!!
                    if let Some(ea) = ring_edges[i] {
                        let lp = raw.insert_loop(Loop {
                            face: fid,
                            fins: Vec::new(),
                        })?;
                        let fin = raw.insert_fin(Fin {
                            owner: lp,
                            edge: ea,
                            sense: Sense::Positive,
                        })?;
                        raw.loop_mut(lp)?.fins.push(fin);
                        raw.face_mut(fid)?.loops.push(lp);
                        raw.edge_mut(ea)?.fins.push(fin);
                    }
                    if let Some(eb) = ring_edges[(i + 1) % n] {
                        let lp = raw.insert_loop(Loop {
                            face: fid,
                            fins: Vec::new(),
                        })?;
                        let fin = raw.insert_fin(Fin {
                            owner: lp,
                            edge: eb,
                            sense: Sense::Negative,
                        })?;
                        raw.loop_mut(lp)?.fins.push(fin);
                        raw.face_mut(fid)?.loops.push(lp);
                        raw.edge_mut(eb)?.fins.push(fin);
                    }
                    shell_faces.push(fid);
                } else if dr.abs() <= p.linear() {
                    // Vertical cylindrical wall at `r = a.x`!
                    // Outward 2D normal is `(dz, 0)`: if `dz > 0`, outward `+r` (`Sense::Positive`); if `dz < 0`, inward `-r` (`Sense::Negative`)!
                    let z_lo = a.y.min(b.y);
                    let cyl_frame =
                        Frame::new(frame.origin() + frame.z() * z_lo, frame.z(), frame.x(), &p)?;
                    let sid = raw
                        .geom_mut()
                        .add_surface(Surface::Cylinder(Cylinder::new(cyl_frame, a.x, &p)?))?;
                    let f_sense = if dz > 0.0 {
                        Sense::Positive
                    } else {
                        Sense::Negative
                    };
                    let fid = raw.insert_face(Face {
                        front: Some(front),
                        back: Some(back),
                        loops: Vec::new(),
                        surface: Some(sid),
                        sense: f_sense,
                    })?;
                    for (end_idx, fin_sense) in
                        [(i, Sense::Positive), ((i + 1) % n, Sense::Negative)]
                    {
                        if let Some(eid) = ring_edges[end_idx] {
                            let lp = raw.insert_loop(Loop {
                                face: fid,
                                fins: Vec::new(),
                            })?;
                            let fin = raw.insert_fin(Fin {
                                owner: lp,
                                edge: eid,
                                sense: fin_sense,
                            })?;
                            raw.loop_mut(lp)?.fins.push(fin);
                            raw.face_mut(fid)?.loops.push(lp);
                            raw.edge_mut(eid)?.fins.push(fin);
                            let v_val = rz[end_idx].y - z_lo;
                            raw.set_fin_geometry(
                                fin,
                                FinGeometry {
                                    pcurve: boundary::line(
                                        Point3::new(0.0, v_val, 0.0),
                                        Point3::new(TAU, v_val, 0.0),
                                    )?,
                                    edge_range: ParamRange::FULL_TURN,
                                },
                            )?;
                        }
                    }
                    shell_faces.push(fid);
                } else {
                    // Conical wall (`dr != 0 && dz != 0`)!
                    // Natural `Cone` normal points radially outward (`+r`); our desired normal has radial component `dz.signum()`!
                    let h_seg = dz.abs();
                    let (r_bot, r_top, z_bot, z_top) = if a.y < b.y {
                        (a.x, b.x, a.y, b.y)
                    } else {
                        (b.x, a.x, b.y, a.y)
                    };
                    let growing = r_top > r_bot;
                    let cone_frame = if growing {
                        Frame::new(frame.origin() + frame.z() * z_bot, frame.z(), frame.x(), &p)?
                    } else {
                        Frame::new(
                            frame.origin() + frame.z() * z_top,
                            -frame.z(),
                            frame.x(),
                            &p,
                        )?
                    };
                    let r0 = r_bot.min(r_top);
                    let semi = (r_top - r_bot).abs().atan2(h_seg);
                    let sid = raw
                        .geom_mut()
                        .add_surface(Surface::Cone(Cone::new(cone_frame, r0, semi, &p)?))?;
                    let f_sense = if dz > 0.0 {
                        Sense::Positive
                    } else {
                        Sense::Negative
                    };
                    let fid = raw.insert_face(Face {
                        front: Some(front),
                        back: Some(back),
                        loops: Vec::new(),
                        surface: Some(sid),
                        sense: f_sense,
                    })?;
                    for (end_idx, fin_sense) in
                        [(i, Sense::Positive), ((i + 1) % n, Sense::Negative)]
                    {
                        if let Some(eid) = ring_edges[end_idx] {
                            let lp = raw.insert_loop(Loop {
                                face: fid,
                                fins: Vec::new(),
                            })?;
                            let fin = raw.insert_fin(Fin {
                                owner: lp,
                                edge: eid,
                                sense: fin_sense,
                            })?;
                            raw.loop_mut(lp)?.fins.push(fin);
                            raw.face_mut(fid)?.loops.push(lp);
                            raw.edge_mut(eid)?.fins.push(fin);
                            let v_val = if growing {
                                rz[end_idx].y - z_bot
                            } else {
                                z_top - rz[end_idx].y
                            };
                            let uv_line = if growing {
                                boundary::line(
                                    Point3::new(0.0, v_val, 0.0),
                                    Point3::new(TAU, v_val, 0.0),
                                )?
                            } else {
                                boundary::line(
                                    Point3::new(TAU, v_val, 0.0),
                                    Point3::new(0.0, v_val, 0.0),
                                )?
                            };
                            raw.set_fin_geometry(
                                fin,
                                FinGeometry {
                                    pcurve: uv_line,
                                    edge_range: ParamRange::FULL_TURN,
                                },
                            )?;
                        }
                    }
                    shell_faces.push(fid);
                }
            }

            raw.shell_mut(front)?.faces = shell_faces.clone();
            raw.shell_mut(back)?.faces = shell_faces;
            body_check_complete(m, body)?;
            Ok(body)
        })
    } else {
        // Partial revolution (`0 < eff_angle < TAU`):
        // Construct start meridian cap (`theta = 0`), end meridian cap (`theta = eff_angle`),
        // and revolved NURBS / analytic side faces (triangular when one endpoint has `r == 0`, quad otherwise!).
        let (sin_a, cos_a) = eff_angle.sin_cos();
        let start_plane_frame = Frame::new(frame.origin(), -frame.y(), frame.x(), &p)?;
        let end_radial = frame.x() * cos_a + frame.y() * sin_a;
        let end_normal = frame.y() * cos_a - frame.x() * sin_a;
        let end_plane_frame = Frame::new(frame.origin(), end_normal, end_radial, &p)?;

        let pt_at = |q: Point2, theta: f64| -> Point3 {
            let (s, c) = theta.sin_cos();
            frame.origin() + (frame.x() * c + frame.y() * s) * q.x + frame.z() * q.y
        };
        let arc_curve = |q: Point2| -> Result<BCurve> {
            let single_pt = boundary::line(pt_at(q, 0.0), pt_at(q, 0.0) + frame.z() * p.linear())?;
            let _ = single_pt;
            let spans = (eff_angle / FRAC_PI_2).ceil() as usize;
            let step = eff_angle / (spans as f64);
            let w_mid = (0.5 * step).cos();
            let count = 2 * spans + 1;
            let mut knots = vec![0.0; 3];
            for s in 1..spans {
                knots.extend([s as f64 / spans as f64; 2]);
            }
            knots.extend([1.0; 3]);
            let center = frame.origin() + frame.z() * q.y;
            let r_vec = frame.x() * q.x;
            let t_vec = frame.y() * q.x;
            let mut cpts = Vec::with_capacity(count);
            let mut wts = Vec::with_capacity(count);
            for j in 0..count {
                let th = 0.5 * step * (j as f64);
                let (st, ct) = th.sin_cos();
                let w = if j % 2 == 0 { 1.0 } else { w_mid };
                cpts.push(center + (r_vec * ct + t_vec * st) / w);
                wts.push(w);
            }
            BCurve::new(2, knots, cpts, Some(wts))
        };

        let mut bfaces = Vec::new();
        // Start cap (`theta = 0`): meridian `(r, z)` CCW has normal `+x × +z = -y` == `start_plane_frame.z()`!
        // So `start_cap` has `Sense::Positive` and CCW loop `0 -> 1 -> ... -> n-1`!
        let mut start_edges = Vec::new();
        for i in 0..n {
            let p0 = pt_at(rz[i], 0.0);
            let p1 = pt_at(rz[(i + 1) % n], 0.0);
            let l0 = start_plane_frame.to_local(p0);
            let l1 = start_plane_frame.to_local(p1);
            start_edges.push(BoundaryEdge {
                curve: boundary::line(p0, p1)?,
                uv: Some(boundary::line(
                    Point3::new(l0.x, l0.y, 0.0),
                    Point3::new(l1.x, l1.y, 0.0),
                )?),
            });
        }
        bfaces.push(BoundaryFace {
            surface: Surface::Plane(Plane::new(start_plane_frame)),
            sense: Sense::Positive,
            edges: start_edges,
        });

        // End cap (`theta = eff_angle`): `end_plane_frame.z()` points outward (`+theta`), while `(end_radial, +z)`
        // has normal `end_radial × +z = -end_normal`! So in `end_plane_frame`, outward CCW reverses meridian order!
        let mut end_edges = Vec::new();
        for k in 0..n {
            let i0 = (n - k) % n;
            let i1 = (n + n - 1 - k) % n;
            let p0 = pt_at(rz[i0], eff_angle);
            let p1 = pt_at(rz[i1], eff_angle);
            let l0 = end_plane_frame.to_local(p0);
            let l1 = end_plane_frame.to_local(p1);
            end_edges.push(BoundaryEdge {
                curve: boundary::line(p0, p1)?,
                uv: Some(boundary::line(
                    Point3::new(l0.x, l0.y, 0.0),
                    Point3::new(l1.x, l1.y, 0.0),
                )?),
            });
        }
        bfaces.push(BoundaryFace {
            surface: Surface::Plane(Plane::new(end_plane_frame)),
            sense: Sense::Positive,
            edges: end_edges,
        });

        // Revolved side faces:
        // Note: in `revolve_nurbs(seg, origin, +z, eff_angle)`, `du` is along `seg` (`a -> b`), `dv` is along `+theta`.
        // `(dr * r_hat + dz * z_hat) × (+theta_hat) = dr * z_hat - dz * r_hat = -(dz * r_hat - dr * z_hat) = -outward`!
        // So `revolve_nurbs` has inward `du × dv`; therefore `Sense::Negative` gives outward normal!
        // With `Sense::Negative`, CCW around outward normal traverses `a(0) -> b(0)` REVERSED:
        // `a(0) -> a(angle) [if a.r > 0] -> b(angle) -> b(0) [if b.r > 0] -> a(0)`!
        // Let's verify shared edge directions with `start_cap` (`a(0) -> b(0)`) and `end_cap` (`b(angle) -> a(angle)`):
        // - Start seam: `start_cap` has `a(0) -> b(0)`, side face has `b(0) -> a(0)` (opposite! Exact match!).
        // - End seam: `end_cap` has `b(angle) -> a(angle)`, side face has `a(angle) -> b(angle)` (opposite! Exact match!).
        // - Shared axis segment (`a.r == 0 && b.r == 0`): `start_cap` has `a(0) -> b(0)` and `end_cap` has `b(0) -> a(0)` — they ALREADY pair directly across the axis with ZERO side face needed!!
        for i in 0..n {
            let a = rz[i];
            let b = rz[(i + 1) % n];
            if a.x == 0.0 && b.x == 0.0 {
                continue;
            }
            let seg = boundary::line(pt_at(a, 0.0), pt_at(b, 0.0))?;
            let surf = rust_surface::revolve_nurbs(&seg, frame.origin(), frame.z(), eff_angle, &p)?;
            let mut edges = Vec::new();
            // 1. Bottom arc at `u = 0` (`a(0) -> a(angle)`) if `a.x > 0`
            if a.x > 0.0 {
                edges.push(BoundaryEdge {
                    curve: arc_curve(a)?,
                    uv: Some(boundary::line(
                        Point3::new(0.0, 0.0, 0.0),
                        Point3::new(0.0, 1.0, 0.0),
                    )?),
                });
            }
            // 2. End meridian (`u: 0 -> 1` at `v = 1`): `a(angle) -> b(angle)`
            edges.push(BoundaryEdge {
                curve: boundary::line(pt_at(a, eff_angle), pt_at(b, eff_angle))?,
                uv: Some(boundary::line(
                    Point3::new(0.0, 1.0, 0.0),
                    Point3::new(1.0, 1.0, 0.0),
                )?),
            });
            // 3. Top arc at `u = 1` (`b(angle) -> b(0)`) if `b.x > 0`
            if b.x > 0.0 {
                edges.push(BoundaryEdge {
                    curve: arc_curve(b)?.reversed()?,
                    uv: Some(boundary::line(
                        Point3::new(1.0, 1.0, 0.0),
                        Point3::new(1.0, 0.0, 0.0),
                    )?),
                });
            }
            // 4. Start meridian (`u: 1 -> 0` at `v = 0`): `b(0) -> a(0)`
            edges.push(BoundaryEdge {
                curve: boundary::line(pt_at(b, 0.0), pt_at(a, 0.0))?,
                uv: Some(boundary::line(
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::new(0.0, 0.0, 0.0),
                )?),
            });

            bfaces.push(BoundaryFace {
                surface: Surface::BSurface(surf),
                sense: Sense::Negative,
                edges,
            });
        }

        model.transaction(|m| {
            let body = boundary::assemble(m, &bfaces, true)?;
            body_check_complete(m, body)?;
            Ok(body)
        })
    }
}

/// Sweep a planar simple polygon `profile` (expressed in `frame`'s XY plane, or automatically
/// placed in the spine's initial normal plane around `spine(t_lo)` using `frame`'s reference X
/// projected perpendicular to `spine'(t_lo)`) along a smooth `BCurve` `spine` via the
/// double-reflection Rotation-Minimizing Frame (RMF) method (Wang et al., 2008).
pub fn body_create_solid_sweep_rmf(
    model: &mut Model,
    profile: &[Point2],
    spine: &BCurve,
    frame: &Frame,
) -> Result<BodyId> {
    let p = *model.precision();
    let prof = ensure_simple_ccw_profile(profile, &p)?;
    let sr = spine.range();
    let n_stations = 8usize;
    let mut t_vals = Vec::with_capacity(n_stations + 1);
    let mut origins = Vec::with_capacity(n_stations + 1);
    let mut tangents = Vec::with_capacity(n_stations + 1);

    for k in 0..=n_stations {
        let t = sr.lo + (sr.hi - sr.lo) * (k as f64 / n_stations as f64);
        let ev = spine.eval2(t)?;
        let unit_t = ev
            .d1
            .normalized(p.degenerate_length())
            .ok_or_else(|| Error::degenerate("sweep spine has zero tangent velocity"))?;
        t_vals.push(t);
        origins.push(ev.point);
        tangents.push(unit_t);
    }

    // Reject closed/looping spine here (solid sweep with caps requires distinct start/end planes)
    if origins[0].distance(origins[n_stations]) <= p.linear() * 16.0 {
        return Err(Error::unimplemented(
            "closed-loop RMF sweep requires periodic seam welding",
        ));
    }

    // Initial RMF frame `(r0, s0, t0)` at `k = 0`: project `frame.x()` orthogonal to `t0`
    let t0 = tangents[0];
    let mut r_init = frame.x() - t0 * frame.x().dot(t0);
    if r_init.length() <= p.angular() {
        r_init = frame.y() - t0 * frame.y().dot(t0);
    }
    if r_init.length() <= p.angular() {
        r_init = frame.z() - t0 * frame.z().dot(t0);
    }
    let mut r_cur = r_init
        .normalized(p.angular())
        .ok_or_else(|| Error::degenerate("cannot build initial RMF normal"))?;
    let mut frames_x = Vec::with_capacity(n_stations + 1);
    let mut frames_y = Vec::with_capacity(n_stations + 1);
    frames_x.push(r_cur);
    frames_y.push(t0.cross(r_cur));

    // Double-reflection parallel transport (Wang et al. 2008): exact sphere-preserving RMF update!
    let mut max_radius = 0.0_f64;
    for q in &prof {
        max_radius = max_radius.max(q.x.hypot(q.y));
    }
    for k in 0..n_stations {
        let v1 = origins[k + 1] - origins[k];
        let c1 = v1.length_squared();
        if c1 <= p.linear() * p.linear() {
            return Err(Error::degenerate("sweep spine station step collapsed"));
        }
        // Check local curvature self-intersection (`kappa * max_radius < 1`):
        let ev = spine.eval2(t_vals[k])?;
        let speed2 = ev.d1.length_squared();
        let kappa = ev.d1.cross(ev.d2).length() / (speed2 * speed2.sqrt());
        if kappa * max_radius >= 0.95 {
            return Err(Error::degenerate(
                "sweep profile radius exceeds spine radius of curvature (self-intersection)",
            ));
        }

        let r_l = r_cur - v1 * (2.0 / c1 * v1.dot(r_cur));
        let t_l = tangents[k] - v1 * (2.0 / c1 * v1.dot(tangents[k]));
        let v2 = tangents[k + 1] - t_l;
        let c2 = v2.length_squared();
        let r_next = if c2 > p.solver() * p.solver() {
            r_l - v2 * (2.0 / c2 * v2.dot(r_l))
        } else {
            r_l - tangents[k + 1] * tangents[k + 1].dot(r_l)
        };
        r_cur = r_next
            .normalized(p.angular())
            .ok_or_else(|| Error::degenerate("RMF normal degenerated"))?;
        let s_cur = tangents[k + 1]
            .cross(r_cur)
            .normalized(p.angular())
            .ok_or_else(|| Error::degenerate("RMF binormal degenerated"))?;
        frames_x.push(r_cur);
        frames_y.push(s_cur);
    }

    // Build section polygons at each RMF station and loft each profile edge cleanly with `loft_compatible`!
    let m_prof = prof.len();
    let mut bfaces = Vec::with_capacity(m_prof + 2);

    // Start cap (`k = 0`, outward normal `-tangents[0]`):
    let start_frame = Frame::new(origins[0], frames_x[0].cross(frames_y[0]), frames_x[0], &p)?;
    let mut start_cap_edges = Vec::with_capacity(m_prof);
    for i in 0..m_prof {
        let q0 = prof[i];
        let q1 = prof[(i + 1) % m_prof];
        let p0 = origins[0] + frames_x[0] * q0.x + frames_y[0] * q0.y;
        let p1 = origins[0] + frames_x[0] * q1.x + frames_y[0] * q1.y;
        validate_coords_in_box(p0, &p)?;
        start_cap_edges.push(BoundaryEdge {
            curve: boundary::line(p0, p1)?,
            uv: Some(boundary::line(
                Point3::new(q0.x, q0.y, 0.0),
                Point3::new(q1.x, q1.y, 0.0),
            )?),
        });
    }
    bfaces.push(boundary::reverse(&BoundaryFace {
        surface: Surface::Plane(Plane::new(start_frame)),
        sense: Sense::Positive,
        edges: start_cap_edges,
    })?);

    // End cap (`k = n_stations`, outward normal `+tangents[n_stations]`):
    let last = n_stations;
    let end_frame = Frame::new(
        origins[last],
        frames_x[last].cross(frames_y[last]),
        frames_x[last],
        &p,
    )?;
    let mut end_cap_edges = Vec::with_capacity(m_prof);
    for i in 0..m_prof {
        let q0 = prof[i];
        let q1 = prof[(i + 1) % m_prof];
        let p0 = origins[last] + frames_x[last] * q0.x + frames_y[last] * q0.y;
        let p1 = origins[last] + frames_x[last] * q1.x + frames_y[last] * q1.y;
        validate_coords_in_box(p0, &p)?;
        end_cap_edges.push(BoundaryEdge {
            curve: boundary::line(p0, p1)?,
            uv: Some(boundary::line(
                Point3::new(q0.x, q0.y, 0.0),
                Point3::new(q1.x, q1.y, 0.0),
            )?),
        });
    }
    bfaces.push(BoundaryFace {
        surface: Surface::Plane(Plane::new(end_frame)),
        sense: Sense::Positive,
        edges: end_cap_edges,
    });

    // Swept side faces: for each profile segment `i -> i+1`, loft the `[0..=n_stations]` straight segments!
    // In `loft_compatible(seg_sections)`:
    // `u in [0, 1]` runs `q_i -> q_{i+1}`, `v in [0, 1]` runs along `+tangents` (`0 -> last`).
    // Tangent `du` = `q_{i+1} - q_i` (CCW around `+tangent`), `dv` = `+tangent`.
    // For CCW `(dx, dy)` in `(frames_x, frames_y)` with `frames_x × frames_y = +tangent`:
    // `du × dv = (dx X + dy Y) × Z = dx (X × Z) + dy (Y × Z) = -dx Y + dy X = (dy, -dx)` -> **OUTWARD**!
    // And `patch::patch_face(&side)` builds CCW UV boundary:
    // `v = 0` (`u: 0->1`), `u = 1` (`v: 0->1`), `v = 1` (`u: 1->0`), `u = 0` (`v: 1->0`)!
    // Notice `v = 0` has `p_i(0) -> p_{i+1}(0)` while reversed `start_cap` has `p_{i+1}(0) -> p_i(0)`!
    // `v = 1` has `p_{i+1}(1) -> p_i(1)` while `end_cap` has `p_i(1) -> p_{i+1}(1)`!
    // `u = 1` of edge `i` (`v: 0->1`) pairs with `u = 0` of edge `i+1` (`v: 1->0`) — exact identical `iso_curve`s!!
    for i in 0..m_prof {
        let q0 = prof[i];
        let q1 = prof[(i + 1) % m_prof];
        let mut seg_sections = Vec::with_capacity(n_stations + 1);
        for k in 0..=n_stations {
            let p0 = origins[k] + frames_x[k] * q0.x + frames_y[k] * q0.y;
            let p1 = origins[k] + frames_x[k] * q1.x + frames_y[k] * q1.y;
            seg_sections.push(boundary::line(p0, p1)?);
        }
        let side_surf = rust_surface::loft_compatible(&seg_sections, &p)?;
        bfaces.push(crate::patch::patch_face(&side_surf)?);
    }

    model.transaction(|m| {
        let body = boundary::assemble(m, &bfaces, true)?;
        body_check_complete(m, body)?;
        Ok(body)
    })
}

fn normalize_curve_domain_unit(curve: &BCurve) -> Result<BCurve> {
    let r = curve.range();
    let span = r.hi - r.lo;
    if !span.is_finite() || span <= 0.0 {
        return Err(Error::invalid_argument("invalid curve domain"));
    }
    let knots: Vec<f64> = curve
        .knots()
        .iter()
        .map(|&t| ((t - r.lo) / span).clamp(0.0, 1.0))
        .collect();
    BCurve::new(
        curve.degree(),
        knots,
        curve.points().to_vec(),
        curve.weights().map(|w| w.to_vec()),
    )
}

fn unify_bcurves(sections: &[BCurve], p: &Precision) -> Result<Vec<BCurve>> {
    if sections.len() < 2 {
        return Err(Error::invalid_argument(
            "smooth loft requires >= 2 sections",
        ));
    }
    let max_deg = sections.iter().map(BCurve::degree).max().unwrap_or(1);
    let mut elevated = Vec::with_capacity(sections.len());
    for s in sections {
        let norm = normalize_curve_domain_unit(s)?;
        elevated.push(if norm.degree() < max_deg {
            norm.elevate_degree(max_deg)?
        } else {
            norm
        });
    }

    // Collect distinct interior knots + multiplicities across all elevated curves
    let mut target_interior: Vec<(f64, usize)> = Vec::new();
    for c in &elevated {
        let ks = c.knots();
        let mut idx = 0;
        while idx < ks.len() {
            let val = ks[idx];
            let mut count = 1usize;
            while idx + count < ks.len() && (ks[idx + count] - val).abs() <= p.solver() {
                count += 1;
            }
            if val > p.solver() && val < 1.0 - p.solver() {
                if let Some(existing) = target_interior
                    .iter_mut()
                    .find(|(v, _)| (*v - val).abs() <= p.solver() * 8.0)
                {
                    existing.1 = existing.1.max(count);
                } else {
                    target_interior.push((val, count));
                }
            }
            idx += count;
        }
    }
    target_interior.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut unified = Vec::with_capacity(elevated.len());
    for c in &elevated {
        let mut to_insert = Vec::new();
        for &(val, req_mult) in &target_interior {
            let cur_mult = c
                .knots()
                .iter()
                .filter(|&&k| (k - val).abs() <= p.solver() * 8.0)
                .count();
            for _ in cur_mult..req_mult {
                to_insert.push(val);
            }
        }
        let u = if to_insert.is_empty() {
            c.clone()
        } else {
            c.insert_knots(&to_insert)?
        };
        unified.push(u);
    }

    // Canonicalize identical knot vectors to bit-exact representation so `loft_compatible` accepts them
    let canon_knots = unified[0].knots().to_vec();
    let canon_count = unified[0].points().len();
    let mut out = Vec::with_capacity(unified.len());
    for u in unified {
        if u.points().len() != canon_count {
            return Err(Error::internal(
                "knot unification produced mismatched point counts",
            ));
        }
        out.push(BCurve::new(
            max_deg,
            canon_knots.clone(),
            u.points().to_vec(),
            u.weights().map(|w| w.to_vec()),
        )?);
    }
    Ok(out)
}

/// Create a checked smooth solid loft across `>= 2` closed planar `BCurve` section loops
/// (each split into `>= 3` compatible edge curves per section, or single closed periodic-endpoint
/// `BCurve`s split into 4 segments), automatically unifying degrees and knot vectors across sections!
pub fn body_create_solid_smooth_loft(
    model: &mut Model,
    sections: &[Vec<BCurve>],
) -> Result<BodyId> {
    let p = *model.precision();
    if !(2..=32).contains(&sections.len()) {
        return Err(Error::invalid_argument(
            "smooth loft requires between 2 and 32 section loops",
        ));
    }

    // Normalize section edge counts: if each section was passed as 1 closed `BCurve`, split into 4 quarters!
    let mut normalized_loops: Vec<Vec<BCurve>> = Vec::with_capacity(sections.len());
    for sec in sections {
        if sec.len() == 1 {
            let c = normalize_curve_domain_unit(&sec[0])?;
            if c.eval(0.0).point.distance(c.eval(1.0).point) > p.default_local() {
                return Err(Error::invalid_argument(
                    "single-curve loft section must be closed",
                ));
            }
            normalized_loops.push(vec![
                c.trim([0.0, 0.25])?,
                c.trim([0.25, 0.5])?,
                c.trim([0.5, 0.75])?,
                c.trim([0.75, 1.0])?,
            ]);
        } else if sec.len() >= 3 {
            normalized_loops.push(sec.clone());
        } else {
            return Err(Error::invalid_argument(
                "each loft section must be 1 closed curve or >= 3 loop edges",
            ));
        }
    }

    let edge_count = normalized_loops[0].len();
    if normalized_loops.iter().any(|l| l.len() != edge_count) {
        return Err(Error::invalid_argument(
            "smooth loft sections must have matching edge counts (or 1 closed curve each)",
        ));
    }

    // Fit planar end caps at section `0` and section `last`, and check stacking direction!
    let plane_for_section = |sec: &[BCurve]| -> Result<Frame> {
        let p0 = sec[0].eval(sec[0].range().lo).point;
        let p1 = sec[1].eval(sec[1].range().lo).point;
        let p2 = sec[2].eval(sec[2].range().lo).point;
        let mut normal = Vec3::ZERO;
        for edge in sec {
            let r = edge.range();
            let a = edge.eval(r.lo).point - p0;
            let b = edge.eval(r.hi).point - p0;
            normal += a.cross(b);
        }
        let frame = Frame::new(p0, normal, p1 - p0, &p)
            .or_else(|_| Frame::from_axis(p0, (p1 - p0).cross(p2 - p0), &p))?;
        for edge in sec {
            for pt in edge.points() {
                if frame.to_local(*pt).z.abs() > p.default_local() {
                    return Err(Error::invalid_argument(
                        "smooth loft end section is not planar",
                    ));
                }
            }
        }
        Ok(frame)
    };

    let f_first = plane_for_section(&normalized_loops[0])?;
    let last_idx = normalized_loops.len() - 1;
    let f_last = plane_for_section(&normalized_loops[last_idx])?;
    let stack_dir = f_last.origin() - f_first.origin();
    let flip_loops = stack_dir.dot(f_first.z()) < 0.0;

    // Ensure loop orientation makes `(edge_tangent × stack_dir)` point outward!
    let mut loops = normalized_loops;
    if flip_loops {
        for sec in &mut loops {
            sec.reverse();
            for c in sec.iter_mut() {
                *c = c.reversed()?;
            }
        }
    }

    // Unify degree and knots for each corresponding edge slot `j in 0..edge_count` across all sections!
    let mut unified_by_edge: Vec<Vec<BCurve>> = Vec::with_capacity(edge_count);
    for j in 0..edge_count {
        let col: Vec<BCurve> = loops.iter().map(|sec| sec[j].clone()).collect();
        unified_by_edge.push(unify_bcurves(&col, &p)?);
    }

    let make_cap = |sec_idx: usize, frame: Frame, reverse: bool| -> Result<BoundaryFace> {
        let mut edges = Vec::with_capacity(edge_count);
        for col in &unified_by_edge {
            let c = col[sec_idx].clone();
            let uv_pts: Vec<Point3> = c
                .points()
                .iter()
                .map(|&pt| {
                    let loc = frame.to_local(pt);
                    Point3::new(loc.x, loc.y, 0.0)
                })
                .collect();
            let uv = BCurve::new(
                c.degree(),
                c.knots().to_vec(),
                uv_pts,
                c.weights().map(|w| w.to_vec()),
            )?;
            edges.push(BoundaryEdge {
                curve: c,
                uv: Some(uv),
            });
        }
        let face = BoundaryFace {
            surface: Surface::Plane(Plane::new(frame)),
            sense: Sense::Positive,
            edges,
        };
        if reverse {
            boundary::reverse(&face)
        } else {
            Ok(face)
        }
    };

    let f0 = Frame::new(
        f_first.origin(),
        if flip_loops {
            -f_first.z()
        } else {
            f_first.z()
        },
        f_first.x(),
        &p,
    )?;
    let f1 = Frame::new(
        f_last.origin(),
        if flip_loops { -f_last.z() } else { f_last.z() },
        f_last.x(),
        &p,
    )?;

    let mut bfaces = Vec::with_capacity(edge_count + 2);
    bfaces.push(make_cap(0, f0, true)?);
    bfaces.push(make_cap(last_idx, f1, false)?);
    for col in &unified_by_edge {
        let surf = rust_surface::loft_compatible(col, &p)?;
        bfaces.push(crate::patch::patch_face(&surf)?);
    }

    model.transaction(|m| {
        let body = boundary::assemble(m, &bfaces, true)?;
        body_check_complete(m, body)?;
        Ok(body)
    })
}

/// Split a planar or already-trimmed NURBS face (on a `Sheet` or `Solid` body) by a
/// transverse cutting `Plane`, subdividing crossed boundary edges across all adjacent
/// faces and inserting a shared intersection edge with certified UV `FinGeometry`.
pub fn body_split_face_general(
    model: &mut Model,
    body: BodyId,
    face: FaceId,
    cutter: &Plane,
) -> Result<crate::FaceSplit> {
    body_check_complete(model, body)?;
    let p = *model.precision();
    if !model.body_faces(body)?.contains(&face) {
        return Err(Error::invalid_argument(
            "target face does not belong to body",
        ));
    }
    let solid = match model.body(body)?.kind {
        BodyKind::Solid => true,
        BodyKind::Sheet => false,
        _ => {
            return Err(Error::unimplemented(
                "general face split supports Sheet and Solid bodies",
            ));
        }
    };

    let target_data = boundary::extract(model, face)?;
    // Work in positive carrier orientation first, then restore `target_data.sense`
    let pos_face = if target_data.sense == Sense::Negative {
        boundary::reverse(&target_data)?
    } else {
        target_data.clone()
    };

    let plane_surf = Surface::Plane(*cutter);
    let n_cut = cutter.frame().z();
    let o_cut = cutter.frame().origin();

    // Find all strict interior crossings of `pos_face.edges` with `cutter`
    struct EdgeHit {
        edge_idx: usize,
        fraction: f64,
        point: Point3,
        uv: Point3,
    }
    let mut hits = Vec::new();
    for (idx, be) in pos_face.edges.iter().enumerate() {
        let cr = be.curve.range();
        let d_lo = n_cut.dot(be.curve.eval(cr.lo).point - o_cut);
        let d_hi = n_cut.dot(be.curve.eval(cr.hi).point - o_cut);
        if d_lo.abs() <= p.linear() || d_hi.abs() <= p.linear() {
            return Err(Error::unimplemented(
                "cutter plane passes through an existing face vertex",
            ));
        }
        let cs = gensolid_geom::intersect_curve_surface_certified(
            &Curve::BCurve(be.curve.clone()),
            &plane_surf,
            &p,
        )?;
        let root_pts = match cs {
            IntersectionSet::Empty => Vec::new(),
            IntersectionSet::Points(pts) => pts,
            _ => {
                return Err(Error::unimplemented(
                    "cutter plane overlaps or is non-isolated on boundary edge",
                ));
            }
        };
        for root_pt in root_pts {
            // Recover curve parameter `t_best` in `[cr.lo, cr.hi]` corresponding to `root_pt`
            let mut t_best = cr.lo;
            let mut best_d = f64::INFINITY;
            for s_idx in 0..=64 {
                let t_try = cr.lo + (cr.hi - cr.lo) * (s_idx as f64 / 64.0);
                let d = be.curve.eval(t_try).point.distance(root_pt);
                if d < best_d {
                    best_d = d;
                    t_best = t_try;
                }
            }
            for _ in 0..16 {
                let ev = be.curve.eval(t_best);
                let g = n_cut.dot(ev.point - o_cut);
                let dg = n_cut.dot(ev.d1);
                if g.abs() <= p.solver() || dg.abs() <= p.solver() {
                    break;
                }
                t_best = (t_best - g / dg).clamp(cr.lo, cr.hi);
            }
            let frac = (t_best - cr.lo) / (cr.hi - cr.lo);
            if frac > 0.0
                && frac < 1.0
                && be.curve.eval(t_best).point.distance(root_pt) <= p.default_local()
            {
                let uv_curve = be
                    .uv
                    .as_ref()
                    .ok_or_else(|| Error::internal("missing boundary UV curve"))?;
                let ur = uv_curve.range();
                let uv_pt = uv_curve.eval(ur.lo + (ur.hi - ur.lo) * frac).point;
                hits.push(EdgeHit {
                    edge_idx: idx,
                    fraction: frac,
                    point: be.curve.eval(t_best).point,
                    uv: uv_pt,
                });
            }
        }
    }

    if hits.len() != 2 || hits[0].edge_idx == hits[1].edge_idx {
        return Err(Error::unimplemented(
            "general face split requires one simple chord crossing two distinct boundary edges",
        ));
    }

    let h0 = &hits[0];
    let h1 = &hits[1];

    // Build the 3D & UV crossing curve from `h0` to `h1` on `pos_face.surface`:
    let cross_edge = match &pos_face.surface {
        Surface::Plane(pl) => {
            let u0 = pl.frame().to_local(h0.point);
            let u1 = pl.frame().to_local(h1.point);
            BoundaryEdge {
                curve: boundary::line(h0.point, h1.point)?,
                uv: Some(boundary::line(
                    Point3::new(u0.x, u0.y, 0.0),
                    Point3::new(u1.x, u1.y, 0.0),
                )?),
            }
        }
        Surface::BSurface(bs) => {
            // Fit exact/certified intersection segment on `bs ∩ cutter` from `(h0.uv, h0.point)` to `(h1.uv, h1.point)`
            let n_fit = 32usize;
            let (ur, vr) = bs.ranges();
            let mut st_3d = Vec::with_capacity(n_fit + 1);
            let mut st_uv = Vec::with_capacity(n_fit + 1);
            let mut uv_pts = Vec::with_capacity(n_fit + 1);
            let mut sp_pts = Vec::with_capacity(n_fit + 1);

            for k in 0..=n_fit {
                let s = k as f64 / n_fit as f64;
                let mut u = h0.uv.x + (h1.uv.x - h0.uv.x) * s;
                let mut v = h0.uv.y + (h1.uv.y - h0.uv.y) * s;
                if k > 0 && k < n_fit {
                    // Newton project `(u, v)` onto `n_cut · (bs(u, v) - o_cut) = 0` along `grad g` in UV!
                    for _ in 0..16 {
                        let ev = bs.eval(u, v);
                        let g = n_cut.dot(ev.point - o_cut);
                        if g.abs() <= p.solver() {
                            break;
                        }
                        let gu = n_cut.dot(ev.du);
                        let gv = n_cut.dot(ev.dv);
                        let denom = gu * gu + gv * gv;
                        if denom <= p.solver() * p.solver() {
                            break;
                        }
                        u = (u - g * gu / denom).clamp(ur.lo, ur.hi);
                        v = (v - g * gv / denom).clamp(vr.lo, vr.hi);
                    }
                } else if k == 0 {
                    u = h0.uv.x;
                    v = h0.uv.y;
                } else {
                    u = h1.uv.x;
                    v = h1.uv.y;
                }
                let pt = bs.eval(u, v).point;
                if n_cut.dot(pt - o_cut).abs() > p.default_local() {
                    return Err(Error::unimplemented(
                        "trimmed NURBS plane cut left cutter tolerance",
                    ));
                }
                uv_pts.push(Point2::new(u, v));
                sp_pts.push(pt);
            }

            let nf = n_fit as f64;
            for k in 0..=n_fit {
                let ev = bs.eval(uv_pts[k].x, uv_pts[k].y);
                let chord = if k == 0 {
                    (sp_pts[1] - sp_pts[0]) * nf
                } else if k == n_fit {
                    (sp_pts[n_fit] - sp_pts[n_fit - 1]) * nf
                } else {
                    (sp_pts[k + 1] - sp_pts[k - 1]) * (0.5 * nf)
                };
                let raw_t = ev.du.cross(ev.dv).cross(n_cut);
                let t3 = if let Some(unit) = raw_t.normalized(p.degenerate_length()) {
                    unit * unit.dot(chord)
                } else {
                    chord
                };
                let g00 = ev.du.length_squared();
                let g01 = ev.du.dot(ev.dv);
                let g11 = ev.dv.length_squared();
                let det = g00 * g11 - g01 * g01;
                if det.abs() <= p.solver() {
                    return Err(Error::degenerate("singular surface metric along cut"));
                }
                let r0 = ev.du.dot(t3);
                let r1 = ev.dv.dot(t3);
                let duv = Vec3::new(
                    (g11 * r0 - g01 * r1) / det,
                    (g00 * r1 - g01 * r0) / det,
                    0.0,
                );
                st_3d.push((sp_pts[k], t3));
                st_uv.push((Point3::new(uv_pts[k].x, uv_pts[k].y, 0.0), duv));
            }

            // Build clamped C1 cubic Hermite `BCurve`s
            let hermite = |sts: &[(Point3, Vec3)]| -> Result<BCurve> {
                let spans = sts.len() - 1;
                let mut knots = vec![0.0; 4];
                for i in 1..spans {
                    let kv = i as f64 / spans as f64;
                    knots.extend([kv, kv]);
                }
                knots.extend([1.0; 4]);
                let dt = 1.0 / (spans as f64);
                let mut cpts = Vec::with_capacity(2 * spans + 2);
                cpts.push(sts[0].0);
                cpts.push(sts[0].0 + sts[0].1 * (dt / 3.0));
                for &(pt, d1) in sts.iter().take(spans).skip(1) {
                    cpts.push(pt - d1 * (dt / 3.0));
                    cpts.push(pt + d1 * (dt / 3.0));
                }
                cpts.push(sts[spans].0 - sts[spans].1 * (dt / 3.0));
                cpts.push(sts[spans].0);
                BCurve::new(3, knots, cpts, None)
            };
            BoundaryEdge {
                curve: hermite(&st_3d)?,
                uv: Some(hermite(&st_uv)?),
            }
        }
        _ => {
            return Err(Error::unimplemented(
                "general face split currently supports Plane and BSurface carriers",
            ));
        }
    };

    let split_be = |be: &BoundaryEdge, frac: f64| -> Result<(BoundaryEdge, BoundaryEdge)> {
        let r = be.curve.range();
        let m = r.lo + (r.hi - r.lo) * frac;
        let left_c = be.curve.trim([r.lo, m])?;
        let right_c = be.curve.trim([m, r.hi])?;
        let (left_u, right_u) = if let Some(uv) = &be.uv {
            let ur = uv.range();
            let um = ur.lo + (ur.hi - ur.lo) * frac;
            (Some(uv.trim([ur.lo, um])?), Some(uv.trim([um, ur.hi])?))
        } else {
            (None, None)
        };
        Ok((
            BoundaryEdge {
                curve: left_c,
                uv: left_u,
            },
            BoundaryEdge {
                curve: right_c,
                uv: right_u,
            },
        ))
    };

    let (e0_a, e0_b) = split_be(&pos_face.edges[h0.edge_idx], h0.fraction)?;
    let (e1_a, e1_b) = split_be(&pos_face.edges[h1.edge_idx], h1.fraction)?;
    let rev_cross = BoundaryEdge {
        curve: cross_edge.curve.reversed()?,
        uv: cross_edge.uv.as_ref().map(BCurve::reversed).transpose()?,
    };

    // Sub-loop A: `e0_a -> cross_edge (h0->h1) -> e1_b -> (h1.edge_idx+1 .. h0.edge_idx)`
    let n_edges = pos_face.edges.len();
    let mut loop_a = vec![e0_a, cross_edge.clone(), e1_b];
    let mut cur = (h1.edge_idx + 1) % n_edges;
    while cur != h0.edge_idx {
        loop_a.push(pos_face.edges[cur].clone());
        cur = (cur + 1) % n_edges;
    }

    // Sub-loop B: `e0_b -> (h0.edge_idx+1 .. h1.edge_idx) -> e1_a -> rev_cross (h1->h0)`
    let mut loop_b = vec![e0_b];
    let mut cur_b = (h0.edge_idx + 1) % n_edges;
    while cur_b != h1.edge_idx {
        loop_b.push(pos_face.edges[cur_b].clone());
        cur_b = (cur_b + 1) % n_edges;
    }
    loop_b.push(e1_a);
    loop_b.push(rev_cross);

    let mut rep_a = BoundaryFace {
        surface: pos_face.surface.clone(),
        sense: Sense::Positive,
        edges: loop_a,
    };
    let mut rep_b = BoundaryFace {
        surface: pos_face.surface.clone(),
        sense: Sense::Positive,
        edges: loop_b,
    };
    if target_data.sense == Sense::Negative {
        rep_a = boundary::reverse(&rep_a)?;
        rep_b = boundary::reverse(&rep_b)?;
    }

    // Map `h0.edge_idx` and `h1.edge_idx` back to topological `EdgeId` + edge-positive fraction!
    let src_fins = &model.loop_(model.face(face)?.loops[0])?.fins;
    let map_cut = |pos_idx: usize, pos_frac: f64| -> Result<(EdgeId, f64)> {
        let (orig_idx, loop_frac) = if target_data.sense == Sense::Negative {
            (n_edges - 1 - pos_idx, 1.0 - pos_frac)
        } else {
            (pos_idx, pos_frac)
        };
        let fin = model.fin(src_fins[orig_idx])?;
        let edge_frac = if fin.sense == Sense::Positive {
            loop_frac
        } else {
            1.0 - loop_frac
        };
        Ok((fin.edge, edge_frac))
    };
    let cuts = [
        map_cut(h0.edge_idx, h0.fraction)?,
        map_cut(h1.edge_idx, h1.fraction)?,
    ];
    let cut_map: BTreeMap<EdgeId, f64> = cuts.into_iter().collect();

    let mut all_faces = Vec::new();
    let mut split_face_indices = [0usize; 2];
    for fid in model.body_faces(body)? {
        if fid == face {
            split_face_indices[0] = all_faces.len();
            all_faces.push(rep_a.clone());
            split_face_indices[1] = all_faces.len();
            all_faces.push(rep_b.clone());
            continue;
        }
        let mut fdata = boundary::extract(model, fid)?;
        let fins = &model.loop_(model.face(fid)?.loops[0])?.fins;
        let mut updated_edges = Vec::new();
        for (be, &fin_id) in fdata.edges.iter().zip(fins) {
            let fin = model.fin(fin_id)?;
            if let Some(&efrac) = cut_map.get(&fin.edge) {
                let lfrac = if fin.sense == Sense::Positive {
                    efrac
                } else {
                    1.0 - efrac
                };
                let (ea, eb) = split_be(be, lfrac)?;
                updated_edges.push(ea);
                updated_edges.push(eb);
            } else {
                updated_edges.push(be.clone());
            }
        }
        fdata.edges = updated_edges;
        all_faces.push(fdata);
    }

    let _ = circle_to_bcurve;
    let _ = Tolerance::new;
    let _ = Line::through;

    model.transaction(|m| {
        let new_body = boundary::assemble(m, &all_faces, solid)?;
        body_check_complete(m, new_body)?;
        let bf = m.body_faces(new_body)?;
        let fa = bf[split_face_indices[0]];
        let fb = bf[split_face_indices[1]];
        let edges_a = m
            .loop_(m.face(fa)?.loops[0])?
            .fins
            .iter()
            .map(|&fn_id| Ok(m.fin(fn_id)?.edge))
            .collect::<Result<Vec<_>>>()?;
        let shared = m
            .loop_(m.face(fb)?.loops[0])?
            .fins
            .iter()
            .map(|&fn_id| Ok(m.fin(fn_id)?.edge))
            .collect::<Result<Vec<_>>>()?
            .into_iter()
            .find(|e| edges_a.contains(e))
            .ok_or_else(|| Error::internal("split faces do not share intersection edge"))?;
        Ok(crate::FaceSplit {
            body: new_body,
            faces: [fa, fb],
            intersection: shared,
        })
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::f64::consts::PI;

    use gensolid_core::Precision;
    use gensolid_geom::BSurface;
    use proptest::prelude::*;

    use super::*;
    use crate::body_ask_mass_properties;

    #[test]
    fn concave_and_axis_touching_revolutions_match_pappus_volume() {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);
        let frame = Frame::WORLD;

        // Concave L-section `[1, 3] x [0, 2] \ [2, 3] x [1, 2]`:
        // `V = pi * ((3^2 - 1^2) * 1 + (2^2 - 1^2) * 1) = pi * (8 + 3) = 11 * pi`
        let l_profile = [
            Point2::new(1.0, 0.0),
            Point2::new(3.0, 0.0),
            Point2::new(3.0, 1.0),
            Point2::new(2.0, 1.0),
            Point2::new(2.0, 2.0),
            Point2::new(1.0, 2.0),
        ];
        let full_l =
            body_create_solid_revolution_general(&mut model, &l_profile, TAU, &frame).unwrap();
        let mass_full = body_ask_mass_properties(&model, full_l).unwrap();
        assert!((mass_full.volume - 11.0 * PI).abs() <= p.default_local() * 32.0);

        let half_l =
            body_create_solid_revolution_general(&mut model, &l_profile, PI, &frame).unwrap();
        let mass_half = body_ask_mass_properties(&model, half_l).unwrap();
        assert!(
            (mass_half.volume - 5.5 * PI).abs() <= p.default_local() * 32.0,
            "got {} expected {}",
            mass_half.volume,
            5.5 * PI
        );

        // Axis-touching right triangle `(0, 0) -> (2, 0) -> (0, 3)`: cone of radius 2, height 3 (`V = 4 * pi`)
        let cone_tri = [
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 0.0),
            Point2::new(0.0, 3.0),
        ];
        let rev_cone =
            body_create_solid_revolution_general(&mut model, &cone_tri, TAU, &frame).unwrap();
        let mass_cone = body_ask_mass_properties(&model, rev_cone).unwrap();
        assert!((mass_cone.volume - 4.0 * PI).abs() <= p.default_local() * 32.0);

        let wedged_cone =
            body_create_solid_revolution_general(&mut model, &cone_tri, PI, &frame).unwrap();
        let mass_wedge = body_ask_mass_properties(&model, wedged_cone).unwrap();
        assert!((mass_wedge.volume - 2.0 * PI).abs() <= p.default_local() * 32.0);
    }

    #[test]
    fn smooth_loft_unifies_incompatible_degrees_and_knots() {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);

        // Section 0 at z = 0: degree-1 square loop `[-1, 1]^2`
        let sq = |z: f64, half: f64| -> Vec<BCurve> {
            let pts = [
                Point3::new(-half, -half, z),
                Point3::new(half, -half, z),
                Point3::new(half, half, z),
                Point3::new(-half, half, z),
            ];
            (0..4)
                .map(|i| boundary::line(pts[i], pts[(i + 1) % 4]).unwrap())
                .collect()
        };
        let sec0 = sq(0.0, 1.0);

        // Section 1 at z = 1.5: degree-2 multi-span curved loop with interior knot at 0.5!
        let make_curved_edge = |a: Point3, b: Point3, bulge: Vec3| -> BCurve {
            let mid = Point3::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y), 0.5 * (a.z + b.z)) + bulge;
            let q0 = Point3::new(
                0.5 * (a.x + mid.x),
                0.5 * (a.y + mid.y),
                0.5 * (a.z + mid.z),
            );
            let q1 = Point3::new(
                0.5 * (mid.x + b.x),
                0.5 * (mid.y + b.y),
                0.5 * (mid.z + b.z),
            );
            BCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
                vec![a, q0, q1, b],
                None,
            )
            .unwrap()
        };
        let c1 = [
            Point3::new(-1.2, -1.2, 1.5),
            Point3::new(1.2, -1.2, 1.5),
            Point3::new(1.2, 1.2, 1.5),
            Point3::new(-1.2, 1.2, 1.5),
        ];
        let bulges = [
            Vec3::new(0.0, -0.3, 0.0),
            Vec3::new(0.3, 0.0, 0.0),
            Vec3::new(0.0, 0.3, 0.0),
            Vec3::new(-0.3, 0.0, 0.0),
        ];
        let sec1: Vec<BCurve> = (0..4)
            .map(|i| make_curved_edge(c1[i], c1[(i + 1) % 4], bulges[i]))
            .collect();

        // Section 2 at z = 3.0: degree-3 smaller square
        let sec2: Vec<BCurve> = sq(3.0, 0.8)
            .into_iter()
            .map(|c| c.elevate_degree(3).unwrap())
            .collect();

        let lofted = body_create_solid_smooth_loft(&mut model, &[sec0, sec1, sec2]).unwrap();
        let mass = body_ask_mass_properties(&model, lofted).unwrap();
        assert!(mass.volume > 8.0 && mass.volume < 18.0);
    }

    #[test]
    fn general_face_split_handles_repeated_nonparallel_cuts_on_trimmed_faces() {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);
        let surf = BSurface::new(
            2,
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            3,
            3,
            vec![
                Point3::new(0.0, 0.0, 1.0),
                Point3::new(0.0, 1.0, 1.15),
                Point3::new(0.0, 2.0, 1.0),
                Point3::new(1.0, 0.0, 1.15),
                Point3::new(1.0, 1.0, 1.35),
                Point3::new(1.0, 2.0, 1.15),
                Point3::new(2.0, 0.0, 1.0),
                Point3::new(2.0, 1.0, 1.15),
                Point3::new(2.0, 2.0, 1.0),
            ],
            None,
        )
        .unwrap();
        let body = crate::body_create_solid_surface_prism(&mut model, &surf, 1.0).unwrap();
        let before = body_ask_mass_properties(&model, body).unwrap();
        let top_face = model
            .body_faces(body)
            .unwrap()
            .into_iter()
            .find(|&f| {
                matches!(
                    model
                        .geom()
                        .surface(model.face(f).unwrap().surface.unwrap())
                        .unwrap(),
                    Surface::BSurface(_)
                )
            })
            .unwrap();

        let cut1 = Plane::new(
            Frame::from_axis(Point3::new(0.95, 1.0, 0.0), Vec3::new(1.0, 0.2, 0.0), &p).unwrap(),
        );
        let split1 = body_split_face_general(&mut model, body, top_face, &cut1).unwrap();
        let cut2 = Plane::new(
            Frame::from_axis(Point3::new(0.95, 1.05, 0.0), Vec3::new(-0.15, 1.0, 0.0), &p).unwrap(),
        );
        let split2 =
            body_split_face_general(&mut model, split1.body, split1.faces[0], &cut2).unwrap();
        let after = body_ask_mass_properties(&model, split2.body).unwrap();
        assert!((after.volume - before.volume).abs() <= p.default_local() * 64.0);

        // Also verify `edge_split_trimmed` on the curved NURBS intersection edge!
        let esplit = crate::edge_split_trimmed(&mut model, split2.intersection, 0.4).unwrap();
        assert_ne!(esplit.original_edge, esplit.new_edge);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(12))]
        #[test]
        fn rmf_sweep_along_curved_3d_spine_passes_check_and_has_expected_volume(
            ox in -4.0f64..4.0,
            oy in -4.0f64..4.0,
            oz in -4.0f64..4.0,
            ax in -0.6f64..0.6,
            ay in -0.6f64..0.6,
            half_w in 0.12f64..0.35,
            half_h in 0.12f64..0.35,
            bend in 0.2f64..0.9,
        ) {
            let p = Precision::DEFAULT;
            let frame = Frame::from_axis(Point3::new(ox, oy, oz), Vec3::new(ax, ay, 1.0), &p).unwrap();
            let mut model = Model::new(p);
            let spine = BCurve::new(
                3,
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                vec![
                    frame.origin(),
                    frame.origin() + frame.z() * 1.2 + frame.x() * (0.3 * bend),
                    frame.origin() + frame.z() * 2.4 + frame.x() * bend + frame.y() * (0.4 * bend),
                    frame.origin() + frame.z() * 3.6 + frame.x() * bend + frame.y() * bend,
                ],
                None,
            ).unwrap();
            let profile = [
                Point2::new(-half_w, -half_h),
                Point2::new(half_w, -half_h),
                Point2::new(half_w, half_h),
                Point2::new(-half_w, half_h),
            ];
            let swept = body_create_solid_sweep_rmf(&mut model, &profile, &spine, &frame).unwrap();
            let mass = body_ask_mass_properties(&model, swept).unwrap();
            let area = 4.0 * half_w * half_h;
            // Arc length of spine is >= chord length (> 3.6) and < control polygon length (< 5.5)
            prop_assert!(mass.volume > area * 3.4 && mass.volume < area * 5.6);
        }
    }
}
