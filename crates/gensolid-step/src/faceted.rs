//! Import planar FACETED_BREP faces as their original polygons. Each distinct
//! CARTESIAN_POINT ID denotes one vertex and each unordered pair one edge.
//! No spatial welding or triangulation is performed.

use super::*;
use gensolid_topo::{EdgeId, VertexId};
use std::collections::hash_map::Entry;

#[derive(Default)]
struct Connectivity {
    vertices: HashMap<u32, VertexId>,
    edges: HashMap<(u32, u32), EdgeId>,
}

impl Connectivity {
    fn corner(
        &mut self,
        model: &mut Model,
        data: &HashMap<u32, Instance>,
        id: u32,
    ) -> Result<VertexId> {
        Ok(match self.vertices.entry(id) {
            Entry::Occupied(v) => *v.get(),
            Entry::Vacant(v) => *v.insert(model.raw().insert_vertex(Vertex {
                point: cartesian(data, id)?,
                tolerance: None,
            })?),
        })
    }

    fn segment(
        &mut self,
        model: &mut Model,
        data: &HashMap<u32, Instance>,
        a: u32,
        b: u32,
    ) -> Result<(EdgeId, Sense)> {
        let key = (a.min(b), a.max(b));
        let sense = if a < b {
            Sense::Positive
        } else {
            Sense::Negative
        };
        if let Some(id) = self.edges.get(&key) {
            return Ok((*id, sense));
        }
        let start = self.corner(model, data, key.0)?;
        let end = self.corner(model, data, key.1)?;
        let line = Line::through(
            model.vertex(start)?.point,
            model.vertex(end)?.point,
            model.precision(),
        )?;
        let curve = model.raw().geom_mut().add_curve(Curve::Line(line))?;
        let edge = model.raw().insert_edge(Edge {
            curve: Some(curve),
            start: Some(start),
            end: Some(end),
            fins: Vec::new(),
            tolerance: None,
        })?;
        self.edges.insert(key, edge);
        Ok((edge, sense))
    }
}

fn polygon(data: &HashMap<u32, Instance>, bound: u32) -> Result<(u32, Vec<u32>)> {
    let b = instance(data, bound)?;
    if !matches!(b.type_name.as_str(), "FACE_BOUND" | "FACE_OUTER_BOUND") {
        return Err(Error::unsupported(
            "STEP faceted solid requires face bounds",
        ));
    }
    let [Value::Ref(id), Value::Bool(forward)] = name_skipped(&b.args)? else {
        return Err(Error::parse("malformed STEP polygon bound"));
    };
    let [Value::List(items)] = expect_type(data, *id, "POLY_LOOP")? else {
        return Err(Error::parse("POLY_LOOP requires a point list"));
    };
    let mut ids = items.iter().map(ref_of).collect::<Result<Vec<_>>>()?;
    if ids.len() < 3 || ids.iter().collect::<HashSet<_>>().len() != ids.len() {
        return Err(Error::invalid_argument(
            "POLY_LOOP needs three or more distinct point references",
        ));
    }
    if !forward {
        ids.reverse();
    }
    Ok((*id, ids))
}

pub(crate) fn import(
    model: &mut Model,
    data: &HashMap<u32, Instance>,
    id: u32,
    transfer: &mut Transfer,
) -> Result<BodyId> {
    let [Value::Ref(shell)] = expect_type(data, id, "FACETED_BREP")? else {
        return Err(Error::parse("FACETED_BREP requires one closed shell"));
    };
    let faces = shell_faces(data, *shell)?;
    let mut raw = model.raw();
    let body = raw.insert_body(Body {
        kind: BodyKind::Solid,
        regions: Vec::new(),
    })?;
    let empty = raw.insert_region(Region {
        body,
        solid: false,
        shells: Vec::new(),
    })?;
    let solid = raw.insert_region(Region {
        body,
        solid: true,
        shells: Vec::new(),
    })?;
    raw.body_mut(body)?.regions = vec![empty, solid];
    let (front, back) = insert_shell_pair(model, empty, solid)?;
    transfer.map(*shell, EntityRef::Shell(front));
    transfer.map(*shell, EntityRef::Shell(back));
    let mut topology = Connectivity::default();
    for source in faces {
        let [Value::List(bounds), Value::Ref(surface), Value::Bool(same)] =
            expect_type(data, source, "FACE_SURFACE")?
        else {
            return Err(Error::parse("malformed faceted FACE_SURFACE"));
        };
        let [Value::Ref(bound)] = bounds.as_slice() else {
            return Err(Error::unimplemented(
                "faceted solid needs one polygon per face",
            ));
        };
        let (polygon_id, ids) = polygon(data, *bound)?;
        let [Value::Ref(axis)] = expect_type(data, *surface, "PLANE")? else {
            return Err(Error::parse("malformed STEP faceted plane"));
        };
        let frame = placement(data, *axis, model.precision())?;
        let plane = Surface::Plane(gensolid_geom::Plane::new(frame));
        let carrier = model.raw().geom_mut().add_surface(plane)?;
        let face = model.raw().insert_face(Face {
            front: Some(front),
            back: Some(back),
            loops: Vec::new(),
            surface: Some(carrier),
            sense: if *same {
                Sense::Positive
            } else {
                Sense::Negative
            },
        })?;
        model.raw().shell_mut(front)?.faces.push(face);
        model.raw().shell_mut(back)?.faces.push(face);
        transfer.map(source, EntityRef::Face(face));
        transfer.map(*surface, EntityRef::Face(face));
        let lp = model.raw().insert_loop(Loop {
            face,
            fins: Vec::new(),
        })?;
        model.raw().face_mut(face)?.loops.push(lp);
        transfer.map(*bound, EntityRef::Loop(lp));
        transfer.map(polygon_id, EntityRef::Loop(lp));
        for (a, b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
            let (edge, sense) = topology.segment(model, data, *a, *b)?;
            let fin = model.raw().insert_fin(Fin {
                owner: lp,
                edge,
                sense,
            })?;
            model.raw().edge_mut(edge)?.fins.push(fin);
            model.raw().loop_mut(lp)?.fins.push(fin);
        }
    }
    // Also check orientation against the declared plane. Two opposite uses of
    // each edge alone cannot distinguish a valid shell from an inverted one.
    voids::certify_faceted(model, back)?;
    transfer.vertices(topology.vertices);
    Ok(body)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_check::{CheckOptions, check_body};

    // The third polygon is stored backward. Its bound reverses it.
    const TETRA: &str = "DATA;
        #1=CARTESIAN_POINT('',(0.,0.,0.));
        #2=CARTESIAN_POINT('',(1.,0.,0.));
        #3=CARTESIAN_POINT('',(0.,1.,0.));
        #4=CARTESIAN_POINT('',(0.,0.,1.));
        #5=DIRECTION('',(0.,0.,1.)); #6=DIRECTION('',(0.,1.,0.));
        #7=DIRECTION('',(1.,0.,0.)); #8=DIRECTION('',(1.,1.,1.));
        #10=AXIS2_PLACEMENT_3D('',#1,#5,$); #11=PLANE('',#10);
        #12=AXIS2_PLACEMENT_3D('',#1,#6,$); #13=PLANE('',#12);
        #14=AXIS2_PLACEMENT_3D('',#1,#7,$); #15=PLANE('',#14);
        #16=AXIS2_PLACEMENT_3D('',#2,#8,$); #17=PLANE('',#16);
        #20=POLY_LOOP('',(#1,#3,#2)); #21=FACE_OUTER_BOUND('',#20,.T.);
        #22=POLY_LOOP('',(#1,#2,#4)); #23=FACE_BOUND('',#22,.T.);
        #24=POLY_LOOP('',(#3,#4,#1)); #25=FACE_BOUND('',#24,.F.);
        #26=POLY_LOOP('',(#2,#3,#4)); #27=FACE_BOUND('',#26,.T.);
        #30=FACE_SURFACE('',(#21),#11,.F.); #31=FACE_SURFACE('',(#23),#13,.F.);
        #32=FACE_SURFACE('',(#25),#15,.F.); #33=FACE_SURFACE('',(#27),#17,.T.);
        #40=CLOSED_SHELL('',(#30,#31,#32,#33));
        #41=FACETED_BREP('',#40);
        ENDSEC;";

    #[test]
    fn shared_points_and_senses() -> Result<()> {
        let text = format!(
            "ISO-10303-21;HEADER;
            FILE_DESCRIPTION(('faceted'),'2;1');
            FILE_NAME('tetra','2026-01-01T00:00:00',('a'),('b'),'','','');
            FILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));ENDSEC;{TETRA}END-ISO-10303-21;"
        );
        let doc = read_step(&text, StepOptions::default())?;
        let model = &doc.model;
        let body = doc.bodies[&41];
        assert_eq!(model.body_faces(body)?.len(), 4);
        assert_eq!(model.body_edges(body)?.len(), 6);
        assert_eq!(model.body_vertices(body)?.len(), 4);
        assert!(matches!(doc.sources[&1].as_slice(), [EntityRef::Vertex(_)]));
        let report = check_body(model, body, &CheckOptions::default())?;
        assert!(report.is_valid() && report.unchecked == 0, "{report:?}");
        Ok(())
    }

    #[test]
    fn flipped_face_and_split_vertex_are_rejected() -> Result<()> {
        for bad in [
            TETRA.replace("#17,.T.", "#17,.F."),
            TETRA.replace("#24,.F.", "#24,.T."),
            TETRA
                .replace("#1,#3,#2", "#9,#3,#2")
                .replace("ENDSEC;", "#9=CARTESIAN_POINT('',(0.,0.,0.)); ENDSEC;"),
        ] {
            let mut model = Model::new(Precision::DEFAULT);
            let data = parse::parse_data(&bad)?;
            assert!(import(&mut model, &data, 41, &mut Transfer::default()).is_err());
        }
        Ok(())
    }
}
