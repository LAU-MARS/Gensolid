//! Exercise the native viewer's CPU import without opening a window or selecting a GPU.
#![cfg(feature = "native")]

use gensolid_core::{ErrorCode, Precision, Result};
use gensolid_math::{Point3, Vec3};
use gensolid_viewer::import::step::read;
use gensolid_viewer::scene::{Mesh, Scene};

const BLOCK: &str = include_str!("../../gensolid-step/tests/fixtures/block.step");

fn pair() -> String {
    BLOCK.replacen(
        "DATA;",
        "DATA;
        #406=SHAPE_REPRESENTATION('Pair',(#407,#408),#345);
        #407=MAPPED_ITEM('Rotated',#409,#410);
        #408=MAPPED_ITEM('Translated',#409,#411);
        #409=REPRESENTATION_MAP(#11,#10);
        #410=AXIS2_PLACEMENT_3D('',#412,#13,#414);
        #411=AXIS2_PLACEMENT_3D('',#413,#13,#14);
        #412=CARTESIAN_POINT('',(10.,5.,0.));
        #413=CARTESIAN_POINT('',(20.,3.,0.));
        #414=DIRECTION('',(0.,1.,0.));",
        1,
    )
}

fn near(actual: Point3, expected: Point3) {
    assert!(
        actual.distance(expected) <= Precision::DEFAULT.linear(),
        "{actual:?} differs from {expected:?}"
    );
}

#[test]
fn rotation_and_translation_share_one_local_mesh() -> Result<()> {
    let loaded = read(&pair())?;
    let scene = &loaded.scene;
    assert_eq!(loaded.document.model.bodies().count(), 1);
    assert_eq!(scene.prototypes.len(), 1);
    assert_eq!(scene.prototypes[0].item, 15);
    let mesh = &scene.prototypes[0].mesh;
    assert_eq!(mesh.positions.len(), 8);
    assert_eq!(mesh.triangles.len(), 12);
    assert_eq!(mesh.edges.len(), 12);
    near(mesh.bounds.min(), Point3::ORIGIN);
    near(mesh.bounds.max(), Point3::new(2., 3., 4.));

    assert_eq!(scene.occurrences.len(), 2);
    let first = &scene.occurrences[0];
    let second = &scene.occurrences[1];
    assert_eq!((first.prototype, second.prototype), (0, 0));
    assert_eq!(first.root, 406);
    assert_eq!(first.path, [407]);
    assert_eq!(second.path, [408]);
    assert_eq!(first.name, "Rotated");
    near(first.transform.to_world(Vec3::X), Point3::new(10., 6., 0.));
    near(second.transform.to_world(Vec3::X), Point3::new(21., 3., 0.));
    near(scene.bounds.min(), Point3::new(7., 3., 0.));
    near(scene.bounds.max(), Point3::new(22., 7., 4.));
    Ok(())
}

#[test]
fn conversion_to_millimetres_scales_geometry_and_translation_once() -> Result<()> {
    let source = pair().replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT(.CENTI.,.METRE.)");
    let scene = read(&source)?.scene;
    near(
        scene.prototypes[0].mesh.bounds.max(),
        Point3::new(20., 30., 40.),
    );
    near(
        scene.occurrences[0].transform.origin(),
        Point3::new(100., 50., 0.),
    );
    near(scene.bounds.min(), Point3::new(70., 30., 0.));
    near(scene.bounds.max(), Point3::new(220., 70., 40.));
    Ok(())
}

#[test]
fn repeated_subassemblies_retain_the_full_path_and_composed_frame() -> Result<()> {
    let source = pair().replacen(
        "DATA;",
        "DATA;
        #450=SHAPE_REPRESENTATION('Assembly',(#451,#452),#345);
        #451=MAPPED_ITEM('',#453,#11);
        #452=MAPPED_ITEM('',#453,#454);
        #453=REPRESENTATION_MAP(#11,#406);
        #454=AXIS2_PLACEMENT_3D('',#455,#13,#414);
        #455=CARTESIAN_POINT('',(100.,0.,0.));",
        1,
    );
    let scene = read(&source)?.scene;
    assert_eq!(scene.prototypes.len(), 1);
    assert_eq!(scene.occurrences.len(), 4);
    assert!(
        scene
            .occurrences
            .iter()
            .all(|o| o.prototype == 0 && o.root == 450)
    );
    assert_eq!(scene.occurrences[0].path, [451, 407]);
    let nested = &scene.occurrences[2];
    assert_eq!(nested.path, [452, 407]);
    near(
        nested.transform.to_world(Vec3::X),
        Point3::new(94., 10., 0.),
    );
    Ok(())
}

#[test]
fn bearing_reuses_eight_nested_fastener_stacks() -> Result<()> {
    let loaded = read(include_str!("../examples/assembly.step"))?;
    let scene = &loaded.scene;
    assert_eq!(loaded.document.bodies.len(), 7);
    assert_eq!(scene.prototypes.len(), 7);
    assert_eq!(scene.occurrences.len(), 39);
    assert!(
        scene
            .prototypes
            .iter()
            .all(|p| !p.mesh.triangles.is_empty())
    );
    let washers: Vec<_> = scene
        .occurrences
        .iter()
        .filter(|o| o.path.len() == 2 && o.path.last() == Some(&749))
        .collect();
    assert_eq!(washers.len(), 8);
    assert!(washers.iter().all(|o| o.prototype == washers[0].prototype));
    assert_eq!(washers[0].path, [817, 749]);
    assert_eq!(washers[2].path, [825, 749]);
    near(washers[0].transform.origin(), Point3::new(52., 0., 11.));
    near(washers[2].transform.origin(), Point3::new(0., 52., 11.));
    Ok(())
}

#[test]
fn complete_sphere_displays_without_synthetic_edges() -> Result<()> {
    let source = include_str!("../../gensolid-step/tests/fixtures/sphere.step");
    let scene = read(source)?.scene;
    let mesh = &scene.prototypes[0].mesh;
    assert!(!mesh.triangles.is_empty());
    assert!(mesh.edges.is_empty());
    near(mesh.bounds.max(), Point3::new(2., 2., 2.));
    Ok(())
}

#[test]
fn unsupported_items_cannot_disappear_from_the_assembly() {
    let source = BLOCK.replacen(
        "DATA;",
        "DATA;
        #401=GEOMETRIC_CURVE_SET('',(#402));
        #402=POLYLINE('',(#23,#25));",
        1,
    );
    let error = read(&source).err().unwrap();
    assert_eq!(error.code(), ErrorCode::Unimplemented);
    assert!(error.message().contains("#401"));
}

#[test]
fn invalid_buffers_and_empty_inputs_are_rejected() {
    assert!(read("").is_err());
    assert!(Scene::new(Vec::new(), Vec::new()).is_err());
    let index = Mesh::new(vec![Point3::ORIGIN], vec![], vec![[0, 1]]).unwrap_err();
    assert_eq!(index.code(), ErrorCode::OutOfRange);
    assert!(Mesh::new(vec![Point3::new(f64::NAN, 0., 0.)], vec![], vec![[0, 0]]).is_err());
}
