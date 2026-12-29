//! Transfer model items into solids, sheet shells and wire bodies.
use super::*;
use gensolid_topo::{FaceId, ShellId};

type Data = HashMap<u32, Instance>;

pub(crate) fn selectable(e: &Instance) -> bool {
    e.components.contains_key("MANIFOLD_SOLID_BREP")
        || e.components.contains_key("B_SPLINE_CURVE")
        || matches!(
            e.type_name.as_str(),
            "MANIFOLD_SOLID_BREP"
                | "BREP_WITH_VOIDS"
                | "FACETED_BREP"
                | "SHELL_BASED_SURFACE_MODEL"
                | "FACE_BASED_SURFACE_MODEL"
                | "CONNECTED_FACE_SET"
                | "OPEN_SHELL"
                | "CLOSED_SHELL"
                | "ADVANCED_FACE"
                | "FACE_SURFACE"
                | "GEOMETRIC_SET"
                | "GEOMETRIC_CURVE_SET"
                | "CONNECTED_EDGE_SET"
                | "RECTANGULAR_TRIMMED_SURFACE"
                | "EDGE_BASED_WIREFRAME_MODEL"
                | "EDGE_CURVE"
                | "TRIMMED_CURVE"
                | "COMPOSITE_CURVE"
                | "POLYLINE"
                | "CIRCLE"
                | "ELLIPSE"
                | "BEZIER_CURVE"
                | "B_SPLINE_CURVE_WITH_KNOTS"
        )
}
pub(crate) fn item(
    model: &mut Model,
    data: &Data,
    id: u32,
    state: &mut Transfer,
) -> Result<BodyId> {
    let e = instance(data, id)?;
    if e.components.contains_key("MANIFOLD_SOLID_BREP") {
        return read_solid(model, data, id, state);
    }
    match e.type_name.as_str() {
        "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS" => read_solid(model, data, id, state),
        "FACETED_BREP" => faceted::import(model, data, id, state),
        "RECTANGULAR_TRIMMED_SURFACE" => rectangular::import(model, data, id, state),
        "GEOMETRIC_SET" => {
            if let [patch] = members(e)?.as_slice()
                && instance(data, *patch)?.type_name == "RECTANGULAR_TRIMMED_SURFACE"
            {
                rectangular::import(model, data, *patch, state)
            } else {
                wire(model, data, id, state)
            }
        }
        "SHELL_BASED_SURFACE_MODEL"
        | "FACE_BASED_SURFACE_MODEL"
        | "OPEN_SHELL"
        | "CLOSED_SHELL"
        | "CONNECTED_FACE_SET"
        | "ADVANCED_FACE"
        | "FACE_SURFACE" => sheet(model, data, id, state),
        "GEOMETRIC_CURVE_SET"
        | "CONNECTED_EDGE_SET"
        | "EDGE_BASED_WIREFRAME_MODEL"
        | "EDGE_CURVE"
        | "TRIMMED_CURVE"
        | "COMPOSITE_CURVE"
        | "POLYLINE"
        | "CIRCLE"
        | "ELLIPSE"
        | "BEZIER_CURVE"
        | "B_SPLINE_CURVE_WITH_KNOTS" => wire(model, data, id, state),
        _ if e.components.contains_key("B_SPLINE_CURVE") => wire(model, data, id, state),
        k => Err(Error::unimplemented(format!(
            "STEP representation item {k}"
        ))),
    }
}

pub(crate) fn vertex_loop(
    model: &Model,
    data: &Data,
    face: FaceId,
    bound: u32,
    single: bool,
    state: &mut Transfer,
) -> Result<bool> {
    let e = instance(data, bound)?;
    let [Value::Str(_), Value::Ref(lp), Value::Bool(orientation)] = e.args.as_slice() else {
        return Ok(false);
    };
    if !matches!(e.type_name.as_str(), "FACE_BOUND" | "FACE_OUTER_BOUND")
        || instance(data, *lp)?.type_name != "VERTEX_LOOP"
    {
        return Ok(false);
    }
    let [Value::Ref(vertex)] = expect_type(data, *lp, "VERTEX_LOOP")? else {
        return Err(Error::parse("missing loop vertex"));
    };
    let [Value::Ref(pt)] = expect_type(data, *vertex, "VERTEX_POINT")? else {
        return Err(Error::parse("invalid vertex point"));
    };
    let point = cartesian(data, *pt)?;
    let sid = model
        .face(face)?
        .surface
        .ok_or_else(|| Error::parse("missing vertex loop surface"))?;
    let surface = model.geom().surface(sid)?;
    let p = model.precision();
    if !matches!(surface, Surface::Sphere(_) | Surface::Cone(_))
        || (single && !matches!(surface, Surface::Sphere(_)))
    {
        return Err(Error::unimplemented("unsupported STEP vertex loop surface"));
    }
    // A collapsed parameter bound must be a pole or the apex. Full spheres
    // use the same boundary-free topology as the native sphere primitive.
    let pole = match surface {
        Surface::Sphere(s) => {
            let x = s.frame().to_local(point);
            Vec3::new(x.x, x.y, x.z.abs() - s.radius()).length()
        }
        Surface::Cone(c) => {
            let (r, a) = c.shape();
            (point - (c.frame().origin() - c.frame().z() * (r / a.tan()))).length()
        }
        _ => return Err(Error::unsupported("invalid collapsed face bound")),
    };
    if !pole.is_finite() || pole > p.linear() {
        return Err(Error::invalid_argument(
            "vertex loop is not at a surface singularity",
        ));
    }
    state.vertex_loops.push(StepVertexLoop {
        source: *lp,
        vertex: *vertex,
        face,
        point,
        orientation: *orientation,
    });
    state.map(bound, EntityRef::Face(face));
    state.map(*lp, EntityRef::Face(face));
    Ok(true)
}

fn empty_body(model: &mut Model, kind: BodyKind) -> Result<(BodyId, gensolid_topo::RegionId)> {
    let mut raw = model.raw();
    let body = raw.insert_body(Body {
        kind,
        regions: vec![],
    })?;
    let r = raw.insert_region(Region {
        body,
        solid: false,
        shells: vec![],
    })?;
    raw.body_mut(body)?.regions.push(r);
    Ok((body, r))
}
fn shell(model: &mut Model, region: gensolid_topo::RegionId) -> Result<ShellId> {
    let mut raw = model.raw();
    let sh = raw.insert_shell(Shell {
        region,
        faces: vec![],
        wire_edges: vec![],
        acorn_vertices: vec![],
    })?;
    raw.region_mut(region)?.shells.push(sh);
    Ok(sh)
}
fn members(e: &Instance) -> Result<Vec<u32>> {
    let [Value::Str(_), Value::List(items)] = e.args.as_slice() else {
        return Err(Error::parse(format!("malformed {}", e.type_name)));
    };
    if items.is_empty() {
        return Err(Error::parse("empty geometry or topology set"));
    }
    items.iter().map(ref_of).collect()
}
fn sheet(model: &mut Model, data: &Data, id: u32, state: &mut Transfer) -> Result<BodyId> {
    let e = instance(data, id)?;
    let ids = match e.type_name.as_str() {
        "SHELL_BASED_SURFACE_MODEL" | "FACE_BASED_SURFACE_MODEL" => members(e)?,
        _ => vec![id],
    };
    let (body, region) = empty_body(model, BodyKind::Sheet)?;
    let p = *model.precision();
    let mut vertices = HashMap::new();
    let mut edges = HashMap::new();
    for group in ids {
        let set = instance(data, group)?;
        let faces = match set.type_name.as_str() {
            "OPEN_SHELL" | "CLOSED_SHELL" | "CONNECTED_FACE_SET" => members(set)?,
            "ADVANCED_FACE" | "FACE_SURFACE" => vec![group],
            _ => {
                return Err(Error::unimplemented(format!(
                    "sheet group {}",
                    set.type_name
                )));
            }
        };
        let sh = shell(model, region)?;
        state.map(group, EntityRef::Shell(sh));
        let mut visited = HashSet::new();
        for face in faces {
            if !visited.insert(face) {
                return Err(Error::parse("duplicate sheet face"));
            }
            read_face(
                model,
                data,
                face,
                sh,
                sh,
                &p,
                &mut vertices,
                &mut edges,
                false,
                state,
            )?;
        }
    }
    state.vertices(vertices);
    Ok(body)
}
fn wire(model: &mut Model, data: &Data, id: u32, state: &mut Transfer) -> Result<BodyId> {
    let e = instance(data, id)?;
    let ids = if e.type_name == "EDGE_BASED_WIREFRAME_MODEL" {
        members(e)?
    } else {
        vec![id]
    };
    let (body, r) = empty_body(model, BodyKind::Wire)?;
    let p = *model.precision();
    let mut vertices = HashMap::new();
    let mut edges = HashMap::new();
    for group in ids {
        let set = instance(data, group)?;
        let items = match set.type_name.as_str() {
            "GEOMETRIC_CURVE_SET" | "GEOMETRIC_SET" | "CONNECTED_EDGE_SET" => members(set)?,
            _ => vec![group],
        };
        let sh = shell(model, r)?;
        state.map(group, EntityRef::Shell(sh));
        for item in items {
            if instance(data, item)?.type_name == "EDGE_CURVE" {
                let edge = read_edge_curve(model, data, item, &p, &mut vertices, &mut edges)?;
                if model.raw().shell_mut(sh)?.wire_edges.contains(&edge) {
                    return Err(Error::invalid_argument("duplicate STEP wire edge"));
                }
                model.raw().shell_mut(sh)?.wire_edges.push(edge);
                state.map(item, EntityRef::Edge(edge));
                continue;
            }
            let mut previous = None;
            let mut first = None;
            let segments = exchange::segments(data, item, &p)?;
            let count = segments.len();
            for (i, (source, c)) in segments.into_iter().enumerate() {
                let range = c.range();
                if !range.is_bounded() {
                    return Err(Error::unimplemented("unbounded wire curve"));
                }
                let cid = model.raw().geom_mut().add_curve(c)?;
                let (start, end) = if range.period().is_some() {
                    (None, None)
                } else {
                    let a = model.geom().eval_curve(cid, range.lo)?.point;
                    let b = model.geom().eval_curve(cid, range.hi)?.point;
                    let start = if let Some(prev) = previous {
                        if (model.vertex(prev)?.point - a).length() > p.linear() {
                            return Err(Error::invalid_argument("disconnected composite wire"));
                        }
                        prev
                    } else {
                        model.raw().insert_vertex(Vertex {
                            point: a,
                            tolerance: None,
                        })?
                    };
                    let origin = *first.get_or_insert(start);
                    // Geometric curve sets provide no shared vertex IDs. Join an
                    // endpoint only within model precision at the end of this item.
                    let end = if i + 1 == count
                        && b.distance(model.vertex(origin)?.point) <= p.linear()
                    {
                        origin
                    } else {
                        model.raw().insert_vertex(Vertex {
                            point: b,
                            tolerance: None,
                        })?
                    };
                    previous = Some(end);
                    (Some(start), Some(end))
                };
                let edge = model.raw().insert_edge(Edge {
                    start,
                    end,
                    curve: Some(cid),
                    fins: vec![],
                    tolerance: None,
                })?;
                model.raw().shell_mut(sh)?.wire_edges.push(edge);
                state.map(source, EntityRef::Edge(edge));
                state.map(item, EntityRef::Edge(edge));
            }
        }
    }
    state.vertices(vertices);
    Ok(body)
}

// check_body checks solid and sheet boundaries via their fins. Wire edges
// have no fins, so check their carriers directly after all tolerance decisions.
pub(crate) fn check_wire(model: &Model, body: BodyId) -> Result<()> {
    use gensolid_core::effective_tolerance;
    let p = model.precision();
    let edges = model.body_edges(body)?;
    if edges.is_empty() {
        return Err(Error::invalid_argument("empty STEP wire"));
    }
    for id in edges {
        let e = model.edge(id)?;
        let curve = e
            .curve
            .ok_or_else(|| Error::parse("missing wire carrier"))?;
        let geom = model.geom();
        let range = geom.curve_range(curve)?;
        if e.start.is_none() && !range.periodic {
            return Err(Error::invalid_argument("unbounded STEP wire"));
        }
        if e.start == e.end
            && !range.periodic
            && (!range.is_bounded()
                || geom
                    .eval_curve(curve, range.lo)?
                    .point
                    .distance(geom.eval_curve(curve, range.hi)?.point)
                    > p.linear())
        {
            return Err(Error::invalid_argument(
                "open wire carrier with coincident ends",
            ));
        }
        for v in [e.start, e.end].into_iter().flatten() {
            let vertex = model.vertex(v)?;
            let d = geom.project_to_curve(curve, vertex.point, p)?.distance;
            if d > effective_tolerance(vertex.tolerance, p) + effective_tolerance(e.tolerance, p) {
                return Err(Error::invalid_argument("wire endpoint off carrier"));
            }
        }
    }
    Ok(())
}
