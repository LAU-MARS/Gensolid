//! Public STEP reader tests using one existing OCCT block as a shared prototype.
use gensolid_core::{ErrorCode, Result};
use gensolid_math::{Point3, Vec3};
use gensolid_step::{StepOptions, StepReader};

fn assembly(extra: &str) -> String {
    let data = format!(
        "DATA;
        #401=PRODUCT('JIG','Jig assembly','',(#8));
        #402=PRODUCT_DEFINITION_FORMATION('','',#401);
        #403=PRODUCT_DEFINITION('design','',#402,#9);
        #404=PRODUCT_DEFINITION_SHAPE('','',#403);
        #405=SHAPE_DEFINITION_REPRESENTATION(#404,#406);
        #406=SHAPE_REPRESENTATION('Jig',(#407,#408),#345);
        #407=MAPPED_ITEM('A',#409,#410);
        #408=MAPPED_ITEM('B',#409,#411);
        #409=REPRESENTATION_MAP(#11,#10);
        #410=AXIS2_PLACEMENT_3D('',#412,#13,#414);
        #411=AXIS2_PLACEMENT_3D('',#413,#13,#14);
        #412=CARTESIAN_POINT('',(10.,5.,0.));
        #413=CARTESIAN_POINT('',(20.,3.,0.));
        #414=DIRECTION('',(0.,1.,0.));
        #415=MATERIAL_DESIGNATION('steel',#5);
        #416=PRESENTATION_LAYER_ASSIGNMENT('contacts','',(#17));
        #417=STYLED_ITEM('',(#418),#17);
        #418=PRESENTATION_STYLE_ASSIGNMENT((#419));
        #419=SURFACE_STYLE_USAGE(.BOTH.,#420);
        #420=SURFACE_SIDE_STYLE('',(#421));
        #421=SURFACE_STYLE_FILL_AREA(#422);
        #422=FILL_AREA_STYLE('',(#423));
        #423=FILL_AREA_STYLE_COLOUR('',#424);
        #424=COLOUR_RGB('',1.,0.,0.);
        {extra}"
    );
    include_str!("fixtures/block.step").replacen("DATA;", &data, 1)
}

#[test]
fn transfer_preserves_one_prototype_and_independent_locations() -> Result<()> {
    let reader = StepReader::new(&assembly(""), StepOptions::default())?;
    assert_eq!(reader.assembly().roots, vec![406]);
    let doc = reader.transfer(&[401])?;
    assert_eq!(doc.model.bodies().count(), 1);
    assert_eq!(doc.bodies.len(), 1);
    let body = doc.bodies[&15];
    let checked = gensolid_check::check_body(&doc.model, body, &Default::default())?;
    assert!(checked.is_valid());
    assert_eq!(doc.assembly.occurrences.len(), 2);
    let first = &doc.assembly.occurrences[0];
    assert_eq!(first.product, Some(7));
    assert_eq!(first.path, vec![407]);
    assert_eq!(first.transform.to_world(Vec3::X), Point3::new(10., 6., 0.));
    assert_eq!(doc.metadata.names[&401], "Jig assembly");
    assert_eq!(doc.metadata.materials[0].name, "steel");
    assert_eq!(doc.metadata.materials[0].targets, vec![5]);
    assert_eq!(doc.metadata.layers[0].targets, vec![17]);
    assert_eq!(doc.metadata.colors[0].target, 17);
    assert!(doc.sources.contains_key(&17));
    let one = reader.transfer(&[408])?;
    assert_eq!(one.assembly.occurrences.len(), 1);
    let second = &one.assembly.occurrences[0];
    assert_eq!(second.transform.to_world(Vec3::X), Point3::new(21., 3., 0.));
    assert_eq!(second.item, first.item);
    assert_eq!(reader.transfer(&[7])?.assembly.occurrences.len(), 2);
    assert_eq!(reader.transfer(&[10])?.assembly.occurrences.len(), 2);
    Ok(())
}

#[test]
fn mapped_occurrence_helper_selects_one_location_without_an_extra_root() -> Result<()> {
    let reader = StepReader::new(
        &assembly(
            "
          #450=NEXT_ASSEMBLY_USAGE_OCCURRENCE('A','left','',#403,#5,$);
          #451=PRODUCT_DEFINITION_SHAPE('','',#450);
          #452=SHAPE_DEFINITION_REPRESENTATION(#451,#453);
          #453=SHAPE_REPRESENTATION('left occurrence',(#407),#345);",
        ),
        StepOptions::default(),
    )?;
    assert_eq!(reader.assembly().roots, vec![406]);
    assert_eq!(reader.assembly().occurrences.len(), 2);
    let left = reader.transfer(&[450])?;
    assert_eq!(left.assembly.occurrences.len(), 1);
    assert!(left.assembly.occurrences[0].matches(453));
    assert!(left.assembly.occurrences[0].matches(407));
    Ok(())
}

#[test]
fn a_separate_unsupported_root_does_not_prevent_targeted_transfer() -> Result<()> {
    let reader = StepReader::new(
        &assembly("#430=CSG_SOLID('unsupported',#431); #431=BLOCK('',#11,1.,2.,3.);"),
        StepOptions::default(),
    )?;
    assert_eq!(reader.assembly().roots, vec![406, 430]);
    assert!(matches!(reader.transfer(&[]), Err(e) if e.code()==ErrorCode::Unimplemented));
    assert_eq!(reader.transfer(&[406])?.model.bodies().count(), 1);
    Ok(())
}

#[test]
fn mapped_origin_uses_part_units_and_placement_uses_assembly_units() -> Result<()> {
    let src = assembly("
        #440=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#441,#347)) REPRESENTATION_CONTEXT('',''));
        #441=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.));
        #442=AXIS2_PLACEMENT_3D('',#443,#13,#14);
        #443=CARTESIAN_POINT('',(2.,0.,0.));")
        .replace("(#407,#408),#345", "(#407,#408),#440")
        .replace("REPRESENTATION_MAP(#11,#10)", "REPRESENTATION_MAP(#442,#10)");
    let reader = StepReader::new(&src, StepOptions::default())?;
    let tolerance = gensolid_core::Precision::DEFAULT.linear();
    assert!((reader.units(443)?.length - 1.).abs() <= tolerance);
    assert!((reader.units(412)?.length - 1000.).abs() <= tolerance);
    let selected = reader.transfer(&[407])?;
    let transform = selected.assembly.occurrences[0].transform;
    assert_eq!(
        transform.to_world(Vec3::X * 2.),
        Point3::new(10000., 5000., 0.)
    );
    assert_eq!(transform.origin(), Point3::new(10000., 4998., 0.));
    Ok(())
}
