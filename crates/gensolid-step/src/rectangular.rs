//! Rectangular trimmed surfaces from ISO 10303-42. Retain the source basis
//! surface and restrict it with exact oriented isoparametric edges. A full
//! turn normally creates two UV uses of one edge. At a pole or an apex
//! only the spatially non-collapsed portions form a material boundary.
//! https://www.steptools.com/docs/cislib/html/t_rectangular_trimmed_surface.html

use super::*;
use gensolid_geom::{BCurve, Circle, ParamRange};
use gensolid_math::{Interval, Sign};
use gensolid_topo::{EdgeId, FinGeometry, VertexId};
use std::f64::consts::{FRAC_PI_2, TAU};

#[derive(Clone, Copy)]
struct Span {
    lo: f64,
    hi: f64,
    full: bool,
}

/// Increasing interval on the basis, before applying the trim's orientation.
/// A cyclic direction may pass through the parameter cut once.
fn span(a: f64, b: f64, forward: bool, periodic: bool, p: &Precision) -> Result<Span> {
    let (lo, mut hi) = if forward { (a, b) } else { (b, a) };
    let sign = (Interval::point(hi) - Interval::point(lo)).sign();
    match sign {
        Some(Sign::Positive) => (),
        Some(Sign::Negative) if periodic => {
            // A reversed full turn has congruent endpoints, but its STEP
            // parameter values are distinct. Preserve the intended winding.
            let excess = Interval::point(lo) - Interval::point(hi) - Interval::point(TAU);
            if (excess - Interval::point(p.angular())).sign() == Some(Sign::Positive) {
                return Err(Error::unsupported("multi-turn STEP rectangular trim"));
            }
            hi += TAU;
            if (Interval::point(hi) - Interval::point(lo) - Interval::point(p.angular())).sign()
                != Some(Sign::Positive)
            {
                hi += TAU;
            }
        }
        _ => {
            return Err(Error::invalid_argument(
                "invalid STEP trim limits or direction",
            ));
        }
    }
    let width = Interval::point(hi) - Interval::point(lo);
    if !hi.is_finite()
        || !lo.is_finite()
        || !(hi - lo).is_finite()
        || width.sign() != Some(Sign::Positive)
    {
        return Err(Error::degenerate("empty or nonfinite STEP trim"));
    }
    let full = if periodic {
        let delta = width - Interval::point(TAU);
        // File angle rounding can put a single turn on either side of TAU.
        // The angular resolution bounds that ambiguity. Vertex coincidence
        // is independently checked against linear precision below.
        if (delta - Interval::point(p.angular())).sign() == Some(Sign::Positive) {
            return Err(Error::unsupported("multi-turn STEP rectangular trim"));
        }
        (delta + Interval::point(p.angular())).sign() != Some(Sign::Negative)
    } else {
        false
    };
    Ok(Span { lo, hi, full })
}

fn section(
    basis: &Surface,
    uv: Point3,
    along_u: bool,
    span: Span,
    start: Point3,
    end: Point3,
    p: &Precision,
) -> Result<(Curve, ParamRange)> {
    let range = ParamRange::bounded(span.lo, span.hi);
    let line = || -> Result<_> {
        let c = Line::through(start, end, p)?;
        Ok((Curve::Line(c), ParamRange::bounded(0., start.distance(end))))
    };
    let circle = |frame: Frame, radius: f64| -> Result<_> {
        let c = Circle::new(frame, radius, p)?;
        Ok((Curve::Circle(c), range))
    };
    let latitude = |frame: &Frame, height: f64, radius: f64| {
        circle(
            Frame::new(frame.origin() + frame.z() * height, frame.z(), frame.x(), p)?,
            radius,
        )
    };
    let meridian = |frame: &Frame, major: f64, radius: f64| {
        let (sn, cs) = uv.x.sin_cos();
        let radial = frame.x() * cs + frame.y() * sn;
        let axis = radial.cross(frame.z());
        circle(
            Frame::new(frame.origin() + radial * major, axis, radial, p)?,
            radius,
        )
    };
    match basis {
        Surface::Plane(_) => line(),
        Surface::Cylinder(c) if along_u => latitude(c.frame(), uv.y, c.radius()),
        Surface::Cone(c) if along_u => {
            let (radius, angle) = c.shape();
            latitude(c.frame(), uv.y, radius + uv.y * angle.tan())
        }
        Surface::Cylinder(_) | Surface::Cone(_) => line(),
        Surface::Sphere(s) if along_u => {
            latitude(s.frame(), s.radius() * uv.y.sin(), s.radius() * uv.y.cos())
        }
        Surface::Sphere(s) => meridian(s.frame(), 0., s.radius()),
        Surface::Torus(t) => {
            let (major, minor) = t.radii();
            if along_u {
                latitude(t.frame(), minor * uv.y.sin(), major + minor * uv.y.cos())
            } else {
                meridian(t.frame(), major, minor)
            }
        }
        Surface::BSurface(s) => {
            let fixed = if along_u { uv.y } else { uv.x };
            let c = s.iso_curve(!along_u, fixed)?;
            let bounded = if c.range() == range {
                c
            } else {
                c.trim([span.lo, span.hi])?
            };
            Ok((Curve::BCurve(bounded), range))
        }
        _ => Err(Error::unimplemented(
            "STEP rectangular trim of unsupported basis",
        )),
    }
}

/// Recognize actual singular isoparameters. A distinct near-polar circle
/// must not be replaced with a point just because its radius is small.
fn poles(basis: &Surface, v: Span, p: &Precision) -> Result<[Option<Point3>; 2]> {
    let mut levels = [None; 2];
    match basis {
        Surface::Sphere(s) => {
            for (i, (latitude, side)) in [(v.lo, -1.), (v.hi, 1.)].into_iter().enumerate() {
                let margin =
                    Interval::point(FRAC_PI_2) - Interval::point(side) * Interval::point(latitude);
                match margin.sign() {
                    Some(Sign::Positive) => (),
                    Some(Sign::Negative) => {
                        return Err(Error::invalid_argument(
                            "spherical STEP trim exceeds the latitude domain",
                        ));
                    }
                    _ => {
                        // Only an unresolved interval may use a tolerance fallback.
                        if (latitude - side * FRAC_PI_2).abs() > p.angular()
                            || s.radius() * latitude.cos().abs() > p.default_local()
                        {
                            return Err(Error::unsupported("ambiguous spherical trim endpoint"));
                        }
                        levels[i] = Some(s.frame().origin() + s.frame().z() * (side * s.radius()));
                    }
                }
            }
        }
        Surface::Cone(c) => {
            let (r, a) = c.shape();
            let slope = a.tan();
            let radius = Interval::point(r) + Interval::point(slope) * Interval::point(v.lo);
            match radius.sign() {
                Some(Sign::Positive) => (),
                Some(Sign::Negative) => {
                    return Err(Error::unsupported(
                        "STEP rectangular trim crosses or lies below its cone apex",
                    ));
                }
                _ => {
                    let height = -r / slope;
                    // At cancellation the radius interval can contain zero. Both
                    // the axial and radial offsets must fit local precision.
                    if !height.is_finite()
                        || (height - v.lo).hypot(r + v.lo * slope) > p.default_local()
                    {
                        return Err(Error::unsupported("ambiguous cone apex trim"));
                    }
                    levels[0] = Some(c.frame().origin() + c.frame().z() * height);
                }
            }
        }
        _ => (),
    }
    Ok(levels)
}

pub(crate) fn import(
    model: &mut Model,
    data: &HashMap<u32, Instance>,
    id: u32,
    state: &mut Transfer,
) -> Result<BodyId> {
    let [
        Value::Ref(base),
        Value::Num(u1),
        Value::Num(u2),
        Value::Num(v1),
        Value::Num(v2),
        Value::Bool(usense),
        Value::Bool(vsense),
    ] = expect_type(data, id, "RECTANGULAR_TRIMMED_SURFACE")?
    else {
        return Err(Error::parse("malformed STEP rectangular trim"));
    };
    let p = *model.precision();
    let basis = geometry::read_surface(data, *base, &p)?;
    let u = span(
        *u1,
        *u2,
        *usense,
        matches!(
            basis,
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
        ),
        &p,
    )?;
    let v = span(*v1, *v2, *vsense, matches!(basis, Surface::Torus(_)), &p)?;
    let collapsed = poles(&basis, v, &p)?;
    let cap = u.full && collapsed.iter().any(Option::is_some);
    let surface = model.raw().geom_mut().add_surface(basis)?;
    let uv = [
        Point3::new(u.lo, v.lo, 0.),
        Point3::new(u.hi, v.lo, 0.),
        Point3::new(u.hi, v.hi, 0.),
        Point3::new(u.lo, v.hi, 0.),
    ];
    let mut corners = [None::<VertexId>; 4];
    let mut points = [Point3::ORIGIN; 4];
    for (i, q) in uv.iter().enumerate() {
        let evaluated = model.geom().eval_surface(surface, q.x, q.y)?.point;
        let point = collapsed[i / 2].unwrap_or(evaluated);
        if !point.is_finite() || point.distance(evaluated) > p.default_local() {
            return Err(Error::unsupported(
                "STEP singular trim endpoint is not representable at working precision",
            ));
        }
        let shared = match i {
            1 if u.full || collapsed[0].is_some() => Some(0),
            2 if v.full => Some(1),
            3 if v.full => Some(0),
            3 if u.full || collapsed[1].is_some() => Some(2),
            _ => None,
        };
        if let Some(index) = shared {
            if point.distance(points[index]) > p.linear() {
                return Err(Error::invalid_argument(
                    "STEP seam has inconsistent corners",
                ));
            }
            points[i] = points[index];
            corners[i] = corners[index];
        } else {
            points[i] = point;
            // A complete cap has a single vertex-free circular edge. There
            // is no physical boundary along either chart meridian.
            if !cap {
                corners[i] = Some(model.raw().insert_vertex(Vertex {
                    point,
                    tolerance: None,
                })?);
            }
        }
    }
    let mut raw = model.raw();
    let body = raw.insert_body(Body {
        kind: BodyKind::Sheet,
        regions: vec![],
    })?;
    let region = raw.insert_region(Region {
        body,
        solid: false,
        shells: vec![],
    })?;
    raw.body_mut(body)?.regions.push(region);
    let shell = raw.insert_shell(Shell {
        region,
        faces: vec![],
        wire_edges: vec![],
        acorn_vertices: vec![],
    })?;
    raw.region_mut(region)?.shells.push(shell);
    let positive = usense == vsense;
    let face = raw.insert_face(Face {
        front: Some(shell),
        back: Some(shell),
        surface: Some(surface),
        loops: vec![],
        sense: if positive {
            Sense::Positive
        } else {
            Sense::Negative
        },
    })?;
    raw.shell_mut(shell)?.faces.push(face);
    state.map(*base, EntityRef::Face(face));
    state.map(id, EntityRef::Face(face));
    state.map(id, EntityRef::Body(body));
    if cap && collapsed.iter().all(Option::is_some) {
        // A complete sphere is represented by the natural boundary-free face.
        return Ok(body);
    }
    let lp = raw.insert_loop(Loop { face, fins: vec![] })?;
    raw.face_mut(face)?.loops.push(lp);

    // Each carrier points in increasing basis coordinates. The last two
    // uses are reversed for a positively oriented rectangle.
    let mut sides = [None::<(EdgeId, ParamRange)>; 4];
    for (i, (a, b)) in [(0, 1), (1, 2), (3, 2), (0, 3)].into_iter().enumerate() {
        let along_u = i % 2 == 0;
        if (along_u && collapsed[i / 2].is_some()) || (!along_u && cap) {
            continue;
        }
        let shared = match i {
            2 if v.full => Some(0),
            3 if u.full => Some(1),
            _ => None,
        };
        let (edge, edge_range) = if let Some(index) = shared {
            sides[index].ok_or_else(|| Error::internal("missing opposite STEP seam edge"))?
        } else {
            let (curve, range) = section(
                model.geom().surface(surface)?,
                uv[a],
                along_u,
                if along_u { u } else { v },
                points[a],
                points[b],
                &p,
            )?;
            let cid = model.raw().geom_mut().add_curve(curve)?;
            let edge = model.raw().insert_edge(Edge {
                start: corners[a],
                end: corners[b],
                curve: Some(cid),
                tolerance: None,
                fins: vec![],
            })?;
            (edge, range)
        };
        sides[i] = Some((edge, edge_range));
        let mut raw = model.raw();
        let sense = if (i < 2) == positive {
            Sense::Positive
        } else {
            Sense::Negative
        };
        let fin = raw.insert_fin(Fin {
            owner: lp,
            edge,
            sense,
        })?;
        raw.edge_mut(edge)?.fins.push(fin);
        raw.loop_mut(lp)?.fins.push(fin);
        let pcurve = BCurve::new(
            1,
            vec![edge_range.lo, edge_range.lo, edge_range.hi, edge_range.hi],
            vec![uv[a], uv[b]],
            None,
        )?;
        raw.set_fin_geometry(fin, FinGeometry { pcurve, edge_range })?;
    }
    if !positive {
        model.raw().loop_mut(lp)?.fins.reverse();
    }
    Ok(body)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_check::{CheckOptions, check_body};
    use proptest::prelude::*;

    fn document(basis: &str, limits: &str, extra: &str) -> String {
        format!(
            "ISO-10303-21;HEADER;
            FILE_DESCRIPTION(('trim'),'2;1');
            FILE_NAME('trim','2026-01-01T00:00:00',('a'),('b'),'','','');
            FILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));ENDSEC;DATA;
            #1=CARTESIAN_POINT('',(0.,0.,0.));
            #2=AXIS2_PLACEMENT_3D('',#1,#8,#9);
            #8=DIRECTION('',(0.,0.,1.));#9=DIRECTION('',(1.,0.,0.));
            #3={basis};
            #4=RECTANGULAR_TRIMMED_SURFACE('',#3,{limits});
            {extra}
            ENDSEC;END-ISO-10303-21;"
        )
    }

    fn verify(text: &str, counts: (usize, usize), sense: Sense) -> Result<()> {
        let doc = read_step(text, StepOptions::default())?;
        let m = &doc.model;
        let p = m.precision();
        let bodies: Vec<_> = m.bodies().collect();
        assert_eq!(bodies.len(), 1);
        let body = bodies[0];
        assert_eq!(m.body(body)?.kind, BodyKind::Sheet);
        assert_eq!(
            (m.body_edges(body)?.len(), m.body_vertices(body)?.len()),
            counts
        );
        assert!(check_body(m, body, &CheckOptions::default())?.is_valid());
        let face = m.face(m.body_faces(body)?[0])?;
        assert_eq!(face.sense, sense);
        let surface = face
            .surface
            .ok_or_else(|| Error::internal("missing patch surface"))?;
        let fins = &m.loop_(face.loops[0])?.fins;
        assert_eq!(fins.len(), 4);
        for &f in fins {
            let g = m
                .fin_geometry(f)?
                .ok_or_else(|| Error::internal("missing isoparameter"))?;
            let c = m
                .edge(m.fin(f)?.edge)?
                .curve
                .ok_or_else(|| Error::internal("missing carrier"))?;
            for fraction in [0., 0.25, 0.5, 0.75, 1.] {
                let t = g.edge_range.lo + fraction * (g.edge_range.hi - g.edge_range.lo);
                let uv = g.pcurve.eval(t).point;
                let xyz = m.geom().eval_surface(surface, uv.x, uv.y)?.point;
                assert!(m.geom().eval_curve(c, t)?.point.distance(xyz) <= p.linear());
            }
        }
        Ok(())
    }

    #[test]
    fn rectangular_trim_respects_directions_and_wraps() -> Result<()> {
        verify(
            &document(
                "CYLINDRICAL_SURFACE('',#2,2.)",
                &format!("0.,{TAU},0.,3.,.F.,.T."),
                "",
            ),
            (3, 2),
            Sense::Negative,
        )?;
        verify(
            &document(
                "PLANE('',#2)",
                "2.,-1.,1.,4.,.F.,.T.",
                "#5=GEOMETRIC_SET('',(#4));",
            ),
            (4, 4),
            Sense::Negative,
        )?;
        for basis in [
            "CYLINDRICAL_SURFACE('',#2,3.)",
            "CONICAL_SURFACE('',#2,3.,0.25)",
            "SPHERICAL_SURFACE('',#2,3.)",
            "TOROIDAL_SURFACE('',#2,4.,1.)",
        ] {
            verify(
                &document(basis, "5.,1.,-1.,1.,.T.,.T.", ""),
                (4, 4),
                Sense::Positive,
            )?;
            verify(
                &document(basis, &format!("0.,{TAU},-1.,1.,.T.,.T."), ""),
                (3, 2),
                Sense::Positive,
            )?;
        }
        verify(
            &document(
                "TOROIDAL_SURFACE('',#2,4.,1.)",
                &format!("0.,{TAU},0.,{TAU},.T.,.T."),
                "",
            ),
            (2, 1),
            Sense::Positive,
        )
    }

    #[test]
    fn rectangular_trim_isolates_exact_spline_isocurves() -> Result<()> {
        verify(
            &document(
                "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#5),(#6,#7)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
                "0.25,0.75,0.125,0.875,.T.,.T.",
                "#5=CARTESIAN_POINT('',(0.,1.,0.));#6=CARTESIAN_POINT('',(1.,0.,0.));#7=CARTESIAN_POINT('',(1.,1.,0.5));",
            ),
            (4, 4),
            Sense::Positive,
        )
    }

    #[test]
    fn rejects_flat_inverted_and_multi_turn_intervals() {
        for limits in ["0.,0.,0.,1.,.T.,.T.", "0.,1.,0.,1.,.F.,.T."] {
            assert!(
                read_step(
                    &document("PLANE('',#2)", limits, ""),
                    StepOptions::default()
                )
                .is_err()
            );
        }
        assert!(
            read_step(
                &document("CYLINDRICAL_SURFACE('',#2,1.)", "0.,8.,0.,1.,.T.,.T.", ""),
                StepOptions::default()
            )
            .is_err()
        );
    }

    fn verify_polar_patch(text: &str, count: usize, sense: Sense, full_turn: bool) -> Result<()> {
        let doc = read_step(text, StepOptions::default())?;
        let model = &doc.model;
        let body = doc.bodies[&4];
        assert!(check_body(model, body, &CheckOptions::default())?.is_valid());
        assert_eq!(model.body(body)?.kind, BodyKind::Sheet);
        let faces = model.body_faces(body)?;
        assert_eq!(faces.len(), 1);
        let face = model.face(faces[0])?;
        assert_eq!(face.sense, sense);
        let surface = face
            .surface
            .ok_or_else(|| Error::internal("missing polar surface"))?;
        let vertices = model.body_vertices(body)?;
        assert_eq!(vertices.len(), if full_turn { 0 } else { count });
        assert_eq!(model.body_edges(body)?.len(), count);
        assert_eq!(face.loops.len(), usize::from(count != 0));
        for &lp in &face.loops {
            let fins = &model.loop_(lp)?.fins;
            assert_eq!(fins.len(), count);
            for &f in fins {
                let edge = model.edge(model.fin(f)?.edge)?;
                if full_turn {
                    assert!(edge.start.is_none() && edge.end.is_none());
                } else {
                    assert!(edge.start.is_some() && edge.end.is_some());
                    assert_ne!(edge.start, edge.end);
                }
                let carrier = edge
                    .curve
                    .ok_or_else(|| Error::internal("missing polar edge carrier"))?;
                let g = model
                    .fin_geometry(f)?
                    .ok_or_else(|| Error::internal("missing polar PCurve"))?;
                let r = g.edge_range;
                let start = model.geom().eval_curve(carrier, r.lo)?.point;
                let mid = model.geom().eval_curve(carrier, (r.lo + r.hi) * 0.5)?.point;
                assert!(start.distance(mid) > model.precision().linear());
                for t in [r.lo, (r.lo + r.hi) * 0.5, r.hi] {
                    let q = g.pcurve.eval(t).point;
                    let p = model.geom().eval_surface(surface, q.x, q.y)?.point;
                    assert!(
                        p.distance(model.geom().eval_curve(carrier, t)?.point)
                            <= model.precision().linear()
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn partial_meridians_reuse_poles_without_zero_length_latitudes() -> Result<()> {
        let sphere = "SPHERICAL_SURFACE('',#2,2.)";
        for (limits, n, sense) in [
            (format!("5.,1.,-{FRAC_PI_2},0.,.T.,.T."), 3, Sense::Positive),
            (format!("0.,1.,{FRAC_PI_2},0.,.T.,.F."), 3, Sense::Negative),
            (
                format!("0.,1.,-{FRAC_PI_2},{FRAC_PI_2},.T.,.T."),
                2,
                Sense::Positive,
            ),
        ] {
            verify_polar_patch(&document(sphere, &limits, ""), n, sense, false)?;
        }
        let cone = "CONICAL_SURFACE('',#2,2.,0.7853981633974483)";
        verify_polar_patch(
            &document(cone, "0.,1.,0.,-2.,.T.,.F.", ""),
            3,
            Sense::Negative,
            false,
        )
    }

    #[test]
    fn complete_polar_caps_use_only_their_true_boundaries() -> Result<()> {
        let sphere = "SPHERICAL_SURFACE('',#2,3.)";
        for (v, n) in [
            (format!("-{FRAC_PI_2},0."), 1),
            (format!("0.,{FRAC_PI_2}"), 1),
            (format!("-{FRAC_PI_2},{FRAC_PI_2}"), 0),
        ] {
            verify_polar_patch(
                &document(sphere, &format!("0.,{TAU},{v},.T.,.T."), ""),
                n,
                Sense::Positive,
                true,
            )?;
        }
        verify_polar_patch(
            &document(
                "CONICAL_SURFACE('',#2,0.,0.25)",
                &format!("0.,{TAU},0.,3.,.T.,.T."),
                "",
            ),
            1,
            Sense::Positive,
            true,
        )
    }

    #[test]
    fn reject_out_of_domain_patches_and_preserve_resolvable_small_latitudes() -> Result<()> {
        let sphere = "SPHERICAL_SURFACE('',#2,2.)";
        let cone = "CONICAL_SURFACE('',#2,0.,0.25)";
        for (surface, limits) in [
            (sphere, "0.,1.,0.,2.,.T.,.T."),
            (cone, "0.,1.,-1.,3.,.T.,.T."),
        ] {
            assert!(read_step(&document(surface, limits, ""), StepOptions::default()).is_err());
        }
        let small = FRAC_PI_2 - Precision::DEFAULT.linear() * 4.;
        verify(
            &document(sphere, &format!("0.,1.,0.,{small},.T.,.T."), ""),
            (4, 4),
            Sense::Positive,
        )
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(24))]
        #[test]
        fn polar_wedges_in_rotated_frames(
            a in -1.0f64..1.0,b in -1.0f64..1.0,r in 0.5f64..30.0,
            width in 0.2f64..TAU, sphere in any::<bool>(), near in any::<bool>()
        ) {
            let height=if near {Precision::DEFAULT.degenerate_length()*64.0}else{0.25};
            let (basis,limit)=if sphere {
                (format!("SPHERICAL_SURFACE('',#2,{r})"),format!("{},{}",FRAC_PI_2-height,FRAC_PI_2))
            } else {
                ("CONICAL_SURFACE('',#2,0.,0.5)".to_owned(), format!("0.,{height}"))
            };
            let text=document(&basis,&format!("0.,{width},{limit},.T.,.T."),"")
                .replace("#8=DIRECTION('',(0.,0.,1.))",&format!("#8=DIRECTION('',({a},{b},1.))"));
            prop_assert!(verify_polar_patch(&text,3,Sense::Positive,false).is_ok());
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(16))]
        #[test]
        fn rotated_patches_retain_short_generators(a in -1.0f64..1.0,b in -1.0f64..1.0,r in 1.0f64..10.0,m in 2.0f64..16.0) {
            let height=Precision::DEFAULT.degenerate_length()*m;
            let text=document(&format!("CYLINDRICAL_SURFACE('',#2,{r})"),&format!("0.,{TAU},0.,{height},.T.,.T."),"")
                .replace("#8=DIRECTION('',(0.,0.,1.))",&format!("#8=DIRECTION('',({a},{b},1.))"));
            prop_assert!(verify(&text,(3,2),Sense::Positive).is_ok());
        }
    }
}
