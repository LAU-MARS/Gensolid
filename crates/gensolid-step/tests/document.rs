//! End-to-end document tests, including file contexts and non-solid roots.
use gensolid_check::{CheckOptions, check_body};
use gensolid_core::{ErrorCode, Precision, Result, Tolerance};
use gensolid_geom::{Curve, Surface};
use gensolid_math::{Point3, Vec3};
use gensolid_step::{LengthUnit, StepDocument, StepOptions, StepReader, StepRepair, read_step};
use gensolid_topo::BodyKind;
use proptest::prelude::*;

const BLOCK: &str = include_str!("fixtures/block.step");
const SPHERE: &str = include_str!("fixtures/sphere.step");

fn file(records: &str) -> String {
    format!(
        "ISO-10303-21;HEADER;FILE_DESCRIPTION(('test'),'2;1');FILE_NAME('','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;{records}ENDSEC;END-ISO-10303-21;"
    )
}
fn checked(doc: &StepDocument) -> Result<()> {
    for body in doc.model.bodies() {
        let r = check_body(&doc.model, body, &CheckOptions::default())?;
        assert!(r.is_valid(), "{r:?}");
    }
    Ok(())
}

#[test]
fn spherical_pole_is_preserved_and_off_surface_marker_refused() -> Result<()> {
    let doc = read_step(SPHERE, Default::default())?;
    checked(&doc)?;
    let body = doc.bodies[&15];
    assert_eq!(doc.model.body_edges(body)?.len(), 0);
    assert_eq!(doc.vertex_loops[0].vertex, 20);
    assert_eq!(doc.vertex_loops[0].source, 19);
    assert!((doc.vertex_loops[0].point.z + 2.).abs() < Precision::DEFAULT.linear());
    assert!(read_step(&SPHERE.replace(",-2.));", ",-3.));"), Default::default()).is_err());
    Ok(())
}
#[test]
fn length_context_converts_geometry_and_only_applies_uncertainty_on_request() -> Result<()> {
    let options = StepOptions {
        unit: LengthUnit::Metre,
        use_file_tolerance: true,
        ..Default::default()
    };
    let measured = BLOCK
        .split_once("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(")
        .and_then(|(_, fields)| fields.split_once(')'))
        .unwrap()
        .0;
    let given = options.precision.linear() * 4.0 / 0.0254;
    let src = BLOCK
        .replace(
            &format!("LENGTH_MEASURE({measured})"),
            &format!("LENGTH_MEASURE({given})"),
        )
        .replace(
            "SI_UNIT(.MILLI.,.METRE.)",
            "CONVERSION_BASED_UNIT('INCH',#351)",
        )
        .replace(
            "DATA;",
            "DATA;#351=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#352);
         #352=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));",
        );
    let reader = StepReader::new(&src, options)?;
    let units = reader.units(15)?;
    let p = options.precision;
    assert!((units.length - 0.0254).abs() < p.linear());
    assert!((units.uncertainty.unwrap() - 4.0 * p.linear()).abs() <= p.solver());
    let doc = reader.transfer(&[])?;
    checked(&doc)?;
    let body = doc.bodies[&15];
    let max_z = doc
        .model
        .body_vertices(body)?
        .into_iter()
        .map(|id| doc.model.vertex(id).map(|v| v.point.z))
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .fold(0.0_f64, f64::max);
    assert!((max_z - 4. * 0.0254).abs() < p.linear());
    for edge in doc.model.body_edges(body)? {
        assert_eq!(
            doc.model.edge(edge)?.tolerance.map(|t| t.value()),
            units.uncertainty
        );
    }
    let cyclic = src.replace("LENGTH_MEASURE(25.4),#352", "LENGTH_MEASURE(25.4),#346");
    assert!(StepReader::new(&cyclic, options).is_err());
    Ok(())
}

#[test]
fn one_inconsistent_vertex_requires_bounded_local_healing() -> Result<()> {
    let p = Precision::DEFAULT;
    let delta = p.linear() * 4.;
    let src = BLOCK.replace(
        "#23 = CARTESIAN_POINT('',(0.,0.,0.));",
        &format!("#23 = CARTESIAN_POINT('',({delta},0.,0.));"),
    );
    let opts = |cap| -> Result<StepOptions> {
        Ok(StepOptions {
            healing: Some(Tolerance::new(cap, &p)?),
            ..Default::default()
        })
    };
    assert!(read_step(&src, Default::default()).is_err());
    assert!(read_step(&src, opts(p.linear())?).is_err());
    let doc = read_step(&src, opts(delta * 2.)?)?;
    checked(&doc)?;
    assert!(
        doc.repairs
            .iter()
            .any(|r| matches!(r,StepRepair::VertexTolerance(_,_,v) if *v>=delta))
    );
    Ok(())
}

#[test]
fn disordered_loop_can_be_reconnected_without_moving_vertices() -> Result<()> {
    let src = BLOCK.replace("(#20,#55,#83,#111)", "(#20,#83,#55,#111)");
    let p = Precision::DEFAULT;
    assert!(read_step(&src, StepOptions::default()).is_err());
    let doc = read_step(
        &src,
        StepOptions {
            healing: Some(Tolerance::new(p.linear(), &p)?),
            ..Default::default()
        },
    )?;
    checked(&doc)?;
    assert!(
        doc.repairs
            .iter()
            .any(|r| matches!(r, StepRepair::Reordered(_)))
    );
    Ok(())
}

#[test]
fn independent_open_shell_and_invalid_root_are_isolated() -> Result<()> {
    let src = BLOCK
        .replace(
            "MANIFOLD_SOLID_BREP('',#16)",
            "SHELL_BASED_SURFACE_MODEL('',(#16))",
        )
        .replace(
            "CLOSED_SHELL('',(#17,#137,#237,#284,#331,#338))",
            "OPEN_SHELL('',(#17))",
        )
        .replace(
            "DATA;",
            "DATA; #450=CSG_SOLID('unsupported',#451); #451=BLOCK('',#11,1.,2.,3.);",
        );
    let reader = StepReader::new(&src, StepOptions::default())?;
    assert!(reader.transfer(&[]).is_err());
    let mut roots = reader.transfer_roots();
    let (id, doc) = roots.next().unwrap();
    assert_eq!(id, 10);
    let doc = doc?;
    checked(&doc)?;
    let body = doc.bodies[&15];
    assert_eq!(doc.model.body(body)?.kind, BodyKind::Sheet);
    assert_eq!(doc.model.body_faces(body)?.len(), 1);
    assert_eq!(doc.model.body_edges(body)?.len(), 4);
    assert_eq!(
        roots.next().unwrap().1.err().unwrap().code(),
        ErrorCode::Unimplemented
    );
    Ok(())
}

#[test]
fn bezier_offsets_and_composite_wires_use_real_trimmed_segments() -> Result<()> {
    let src = file(
        "
    #1=CARTESIAN_POINT('',(0.,0.,0.)); #2=DIRECTION('',(1.,0.,0.));
    #3=VECTOR('',#2,2.); #4=LINE('',#1,#3);
    #5=TRIMMED_CURVE('',#4,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(2.)),.T.,.PARAMETER.);
    #6=CARTESIAN_POINT('',(4.,0.,0.)); #7=CARTESIAN_POINT('',(4.,1.,0.));
    #8=BEZIER_CURVE('',1,(#6,#7),.UNSPECIFIED.,.F.,.F.);
    #9=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#5);
    #10=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#8);
    #11=COMPOSITE_CURVE('',(#9,#10),.F.);
    #12=GEOMETRIC_CURVE_SET('',(#11));",
    );
    let doc = read_step(&src, Default::default())?;
    checked(&doc)?;
    let body = doc.bodies[&12];
    assert_eq!(doc.model.body(body)?.kind, BodyKind::Wire);
    assert_eq!(doc.model.body_edges(body)?.len(), 2);
    assert_eq!(doc.model.body_vertices(body)?.len(), 3);
    assert!(doc.sources.contains_key(&10));
    let text = BLOCK.replace(
        "#32 = PLANE('',#33);",
        "#32 = OFFSET_SURFACE('',#400,0.,.F.); #400=PLANE('',#33);",
    );
    checked(&read_step(&text, Default::default())?)
}

#[test]
fn angle_context_controls_trimming_and_mixed_units_normalize_to_mm() -> Result<()> {
    let src=file("
    #1=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3)) REPRESENTATION_CONTEXT('',''));
    #2=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.));
    #3=(CONVERSION_BASED_UNIT('DEGREE',#4) NAMED_UNIT(*) PLANE_ANGLE_UNIT());
    #4=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#5);
    #5=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
    #6=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#7,#5)) REPRESENTATION_CONTEXT('',''));
    #7=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
    #8=SHAPE_REPRESENTATION('',(#9),#1);#9=GEOMETRIC_CURVE_SET('',(#10));
    #10=TRIMMED_CURVE('',#11,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(90.)),.T.,.PARAMETER.);
    #11=CIRCLE('',#12,0.01);#12=AXIS2_PLACEMENT_3D('',#13,#14,#15);
    #13=CARTESIAN_POINT('',(0.,0.,0.));#14=DIRECTION('',(0.,0.,1.));#15=DIRECTION('',(1.,0.,0.));
    #16=SHAPE_REPRESENTATION('',(#17),#6);#17=GEOMETRIC_CURVE_SET('',(#18));
    #18=POLYLINE('',(#19,#20));#19=CARTESIAN_POINT('',(0.,0.,0.));#20=CARTESIAN_POINT('',(1.,0.,0.));");
    let reader = StepReader::new(&src, Default::default())?;
    let doc = reader.transfer(&[])?;
    checked(&doc)?;
    let body = doc.bodies[&9];
    let edge = doc.model.body_edges(body)?[0];
    let end = doc.model.edge(edge)?.end.unwrap();
    assert!(
        doc.model
            .vertex(end)?
            .point
            .distance(Point3::new(0., 10., 0.))
            < Precision::DEFAULT.linear()
    );
    assert!(
        StepReader::new(
            &src,
            StepOptions {
                unit: LengthUnit::Source,
                ..Default::default()
            }
        )
        .is_err()
    );
    Ok(())
}

#[test]
fn exact_bezier_surface_maps_control_grid() -> Result<()> {
    let text = BLOCK
        .replace(
            "#32 = PLANE('',#33);",
            "#32 = BEZIER_SURFACE('',1,1,((#401,#402),(#403,#404)),.PLANE_SURF.,.F.,.F.,.F.);
         #401=CARTESIAN_POINT('',(0.,0.,0.));#402=CARTESIAN_POINT('',(0.,3.,0.));
         #403=CARTESIAN_POINT('',(0.,0.,4.));#404=CARTESIAN_POINT('',(0.,3.,4.));",
        )
        .replace("PCURVE('',#32,", "PCURVE('',#400,")
        .replace("DATA;", "DATA; #400=PLANE('',#33);");
    let doc = read_step(&text, Default::default())?;
    checked(&doc)?;
    let face = doc.model.body_faces(doc.bodies[&15])?[0];
    let surface = doc
        .model
        .geom()
        .surface(doc.model.face(face)?.surface.unwrap())?;
    assert!(matches!(surface, Surface::BSurface(_)));
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]
    #[test]
    fn trim_small_segments_in_random_frames(
        t in -3.0f64..3., x in -10.0f64..10., scale in 2.0f64..20., tiny in any::<bool>()
    ){
        let p=Precision::DEFAULT;
        let length=if tiny {scale*p.degenerate_length()}else{scale};
        let (a,b)=t.sin_cos();
        let text=file(&format!("
        #1=CARTESIAN_POINT('',({x},0.,0.)); #2=DIRECTION('',({a},{b},0.));
        #3=VECTOR('',#2,1.); #4=LINE('',#1,#3);
        #5=TRIMMED_CURVE('',#4,(PARAMETER_VALUE({length})),(PARAMETER_VALUE(0.)),.F.,.PARAMETER.);
        #6=GEOMETRIC_CURVE_SET('',(#5));"));
        let doc=read_step(&text,StepOptions::default()).unwrap();
        checked(&doc).unwrap();
        let id=doc.model.body_edges(doc.bodies[&6]).unwrap()[0];
        let edge=doc.model.edge(id).unwrap();
        let origin=Point3::new(x,0.,0.);
        prop_assert!(doc.model.vertex(edge.start.unwrap()).unwrap().point.distance(origin+Vec3::new(a,b,0.)*length)<p.linear());
        prop_assert!(doc.model.vertex(edge.end.unwrap()).unwrap().point.distance(origin)<p.linear());
        prop_assert!(matches!(doc.model.geom().curve(edge.curve.unwrap()).unwrap(),Curve::BCurve(_)));
    }
}

#[test]
fn product_names_decode_step_unicode_control_sequences() -> Result<()> {
    let text = BLOCK.replace(
        "Open CASCADE STEP translator 7.7 1",
        r"\X2\96F64EF6\X0\\X4\0001F527\X0\",
    );
    let reader = StepReader::new(&text, Default::default())?;
    assert_eq!(reader.metadata().names[&7], "\u{96f6}\u{4ef6}\u{1f527}");
    assert!(StepReader::new(&text.replace("96F64EF6", "XYZ"), Default::default()).is_err());
    Ok(())
}
#[test]
fn contradictory_trim_selectors_do_not_silently_replace_geometry() {
    let src = file(
        "
        #1=CARTESIAN_POINT('',(0.,0.,0.)); #2=DIRECTION('',(1.,0.,0.));
        #3=VECTOR('',#2,1.); #4=LINE('',#1,#3);
        #5=TRIMMED_CURVE('',#4,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(2.),#1),.T.,.PARAMETER.);
        #6=GEOMETRIC_CURVE_SET('',(#5));",
    );
    assert!(read_step(&src, Default::default()).is_err());
    assert!(
        read_step(
            &src.replace(",#1),.T.", ",PARAMETER_VALUE(4.)),.T."),
            Default::default()
        )
        .is_err()
    );
}

#[test]
fn seam_sources_distinguish_both_fins_of_a_single_edge() -> Result<()> {
    let doc = read_step(
        include_str!("fixtures/cylinder.step"),
        StepOptions::default(),
    )?;
    checked(&doc)?;
    assert_eq!(doc.sources[&55], doc.sources[&58]);
    assert_eq!(doc.sources[&55], doc.sources[&59]);
    assert_eq!(doc.sources[&55].len(), 1);
    for (oriented, pcurve, line) in [(54, 70, 72), (104, 63, 65)] {
        assert_eq!(doc.sources[&oriented], doc.sources[&pcurve]);
        assert_eq!(doc.sources[&pcurve], doc.sources[&line]);
        assert_eq!(doc.sources[&pcurve].len(), 1);
    }
    assert_ne!(doc.sources[&63], doc.sources[&70]);
    Ok(())
}

#[test]
fn standalone_wire_without_uv_has_bounded_spatial_range() -> Result<()> {
    let src = file(
        "
    #1=CARTESIAN_POINT('',(0.,0.,0.)); #2=DIRECTION('',(1.,0.,0.));
    #3=VECTOR('',#2,2.); #4=LINE('',#1,#3);
    #5=CARTESIAN_POINT('',(2.,0.,0.)); #6=CARTESIAN_POINT('',(5.,0.,0.));
    #7=VERTEX_POINT('',#5); #8=VERTEX_POINT('',#6);
    #9=EDGE_CURVE('',#8,#7,#4,.F.);",
    );
    let doc = read_step(&src, StepOptions::default())?;
    checked(&doc)?;
    assert_eq!(doc.assembly.roots, vec![9]);
    let edge = doc.model.body_edges(doc.bodies[&9])?[0];
    let range = doc.edge_range(edge)?;
    let p = doc.model.precision();
    assert!((range.lo - 2.).abs() < p.linear());
    assert!((range.hi - 5.).abs() < p.linear());
    Ok(())
}

#[test]
fn mixed_patch_and_wire_set_is_one_selectable_root() -> Result<()> {
    let src = file(
        "
    #1=CARTESIAN_POINT('',(0.,0.,0.)); #2=DIRECTION('',(1.,0.,0.));
    #3=DIRECTION('',(0.,0.,1.)); #4=AXIS2_PLACEMENT_3D('',#1,#3,#2);
    #5=PLANE('',#4); #6=RECTANGULAR_TRIMMED_SURFACE('',#5,0.,3.,0.,2.,.T.,.T.);
    #7=CIRCLE('',#4,2.); #8=GEOMETRIC_SET('',(#6,#7));",
    );
    let reader = StepReader::new(&src, Default::default())?;
    assert_eq!(reader.assembly().roots, vec![8]);
    let doc = reader.transfer(&[8])?;
    checked(&doc)?;
    assert_eq!(doc.model.body(doc.bodies[&6])?.kind, BodyKind::Sheet);
    assert_eq!(doc.model.body(doc.bodies[&7])?.kind, BodyKind::Wire);
    assert_eq!(doc.sources[&8].len(), 2);
    let circle = doc.model.body_edges(doc.bodies[&7])?[0];
    assert!(doc.edge_range(circle)?.periodic);
    let sheet = reader.transfer(&[6])?;
    assert_eq!(sheet.assembly.roots, vec![8]);
    assert_eq!(sheet.sources[&8].len(), 1);
    assert_eq!(sheet.bodies.len(), 1);
    Ok(())
}

#[test]
fn uv_polyline_preserves_segment_breaks_and_checks_each_span() -> Result<()> {
    let src = include_str!("fixtures/cylinder.step").replace(
        "#72 = LINE('',#73,#74);",
        "#72=POLYLINE('',(#73,#119,#120)); #119=CARTESIAN_POINT('',(0.,1.));
         #120=CARTESIAN_POINT('',(0.,3.));",
    );
    let doc = read_step(&src, StepOptions::default())?;
    checked(&doc)?;
    let gensolid_topo::EntityRef::Fin(fin) = doc.sources[&72][0] else {
        return Err(gensolid_core::Error::internal(
            "expected UV curve source on fin",
        ));
    };
    let g = doc.model.fin_geometry(fin)?.unwrap();
    assert_eq!(g.pcurve.points().len(), 3);
    assert_eq!(doc.edge_range(doc.model.fin(fin)?.edge)?, g.edge_range);
    let bad = src.replace(
        "#119=CARTESIAN_POINT('',(0.,1.))",
        "#119=CARTESIAN_POINT('',(1.,1.))",
    );
    assert!(read_step(&bad, StepOptions::default()).is_err());
    Ok(())
}

#[test]
fn abc_source_topology_survives_exact_recovery_of_missing_uv_data() -> Result<()> {
    let src =
        include_str!("../../../corpus/abc-smoke/00000050_80d90bfdd2e74e709956122a_step_000.step");
    let p = Precision::DEFAULT;
    let repair = Tolerance::new(p.default_local(), &p)?;
    for healing in [None, Some(repair)] {
        let doc = read_step(
            src,
            StepOptions {
                healing,
                ..Default::default()
            },
        )?;
        checked(&doc)?;
        let mut counts = [0usize; 5];
        for body in doc.model.bodies() {
            counts[0] += 1;
            counts[1] += doc.model.body_faces(body)?.len();
            counts[2] += doc.model.body_vertices(body)?.len();
            for edge in doc.model.body_edges(body)? {
                counts[3] += 1;
                assert!(doc.edge_range(edge)?.is_bounded());
                for &fin in &doc.model.edge(edge)?.fins {
                    counts[4] += usize::from(doc.model.fin_geometry(fin)?.is_some());
                }
            }
        }
        let expected_uv = if healing.is_some() { 196 } else { 0 };
        assert_eq!(counts, [3, 43, 70, 98, expected_uv]);
        assert_eq!(doc.repairs.len(), expected_uv);
        assert!(
            doc.repairs
                .iter()
                .all(|r| matches!(r, StepRepair::RebuiltPCurve(_)))
        );
    }
    Ok(())
}

#[test]
fn public_occt_examples_transfer_strictly_and_corruption_stays_visible() -> Result<()> {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../corpus");
    let imported = |relative: &str| {
        let data = std::fs::read_to_string(root.join(relative)).unwrap();
        read_step(&data, StepOptions::default())
    };
    for (family, faces) in [
        ("block", 6),
        ("block_with_hole", 10),
        ("cone", 3),
        ("cylinder", 3),
        ("sphere", 1),
        ("torus", 1),
    ] {
        for n in 0..2 {
            let doc = imported(&format!("occt-development/{family}-{n}.step"))?;
            checked(&doc)?;
            assert!(doc.repairs.is_empty());
            assert_eq!(doc.bodies.len(), 1);
            let body = doc.model.bodies().next().unwrap();
            assert_eq!(doc.model.body_faces(body)?.len(), faces);
        }
    }
    for name in ["hollow-block", "hollow-cylinder", "hollow-concave-outer"] {
        let doc = imported(&format!("occt-voids/{name}.step"))?;
        checked(&doc)?;
        assert!(doc.repairs.is_empty());
        assert_eq!(doc.bodies.len(), 1);
        let body = doc.model.bodies().next().unwrap();
        assert_eq!(doc.model.body(body)?.regions.len(), 3);
    }
    for (name, code) in [
        ("invalid-vertex", ErrorCode::InvalidArgument),
        ("missing-reference", ErrorCode::Parse),
    ] {
        let result = imported(&format!("occt-development/{name}.step"));
        assert!(matches!(result, Err(e) if e.code() == code));
    }
    Ok(())
}
