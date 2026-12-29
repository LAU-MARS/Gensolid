//! Independent STEP exports with cavities, using the strict geometry checker.

use super::*;
use gensolid_check::{CheckOptions, check_body};
use gensolid_core::ErrorCode;
use gensolid_math::Frame;
use proptest::prelude::*;

const CYLINDER: &str = include_str!("../../tests/fixtures/hollow_cylinder.step");
const CONCAVE: &str = include_str!("../../tests/fixtures/hollow_concave_outer.step");

fn certify(text: &str) -> Result<()> {
    let model = crate::read_unchecked(text, Precision::DEFAULT)?;
    let body = model.bodies().next().unwrap();
    let report = check_body(&model, body, &CheckOptions::default())?;
    assert!(report.is_valid() && report.unchecked == 0, "{report:?}");
    validate_extended(&model, body)
}

#[test]
fn independent_cylinder_and_concave_exports() -> Result<()> {
    for text in [CYLINDER, CONCAVE] {
        certify(text)?;
        let doc = crate::read_step(text, crate::StepOptions::default())?;
        assert_eq!(doc.bodies.len(), 1);
        assert_eq!(doc.model.body(doc.bodies[&15])?.regions.len(), 3);
        let strict = crate::read_solids(text, Precision::DEFAULT);
        assert!(matches!(strict, Err(e) if e.code() == ErrorCode::Unimplemented));
    }
    Ok(())
}

// Reposition just the cavity or apply an arbitrary rigid change of frame to all
// 3-D carriers. UV data is intrinsic to those frames and remains unchanged.
fn transform(text: &str, frame: &Frame, shift: Vec3, scale: f64) -> String {
    let mut cavity = false;
    let mut out = String::new();
    for line in text.lines() {
        cavity |= line.contains("ORIENTED_CLOSED_SHELL(");
        let mut record = line.to_owned();
        if (line.contains("CARTESIAN_POINT(") || line.contains("DIRECTION("))
            && let Some((prefix, args)) = line.split_once("'',(")
            && let Some(coord) = args.strip_suffix("));")
        {
            let xyz: Vec<f64> = coord.split(',').map(|s| s.parse().unwrap()).collect();
            if let [x, y, z] = xyz.as_slice() {
                let local = Vec3::new(*x, *y, *z);
                let v = if line.contains("DIRECTION(") {
                    frame.vector_to_world(local)
                } else {
                    let p = if cavity { local * scale + shift } else { local };
                    frame.to_world(p).to_vec()
                };
                record = format!("{prefix}'',({:?},{:?},{:?}));", v.x, v.y, v.z);
            }
        }
        out.push_str(&record);
        out.push('\n');
    }
    out
}

#[test]
fn crossing_or_exterior_cavity_refused() {
    for (text, offset) in [
        (CYLINDER, Vec3::new(3.0, 0.0, 0.0)),
        (CYLINDER, Vec3::new(0.0, 0.0, 3.0)),
        (CONCAVE, Vec3::new(2.0, 2.0, 0.0)),
        (CONCAVE, Vec3::new(1.0, 1.0, 0.0)),
    ] {
        assert!(certify(&transform(text, &Frame::WORLD, offset, 1.0)).is_err());
    }
}

#[test]
fn enlarged_local_tolerance_cannot_mask_small_clearance() -> Result<()> {
    let p = Precision::DEFAULT;
    let offset = 2.0 - 4.0 * p.linear();
    let text = transform(CYLINDER, &Frame::WORLD, Vec3::Z * offset, 1.0);
    let mut model = crate::read_unchecked(&text, p)?;
    let body = model.bodies().next().unwrap();
    validate_extended(&model, body)?;
    let tolerance = gensolid_core::Tolerance::new(5.0 * p.linear(), &p)?;
    for v in model.body_vertices(body)? {
        model.raw().vertex_mut(v)?.tolerance = Some(tolerance);
    }
    assert!(validate_extended(&model, body).is_err());
    Ok(())
}

// A boundary-free analytical sphere with its polar VERTEX_LOOP retained by
// the document reader. Distinct prefixes give independent source identities.
fn sphere(prefix: u32, x: f64, z: f64, radius: f64) -> String {
    let pole = z - radius;
    format!(
        "
        #S0 = CLOSED_SHELL('',(#S1));
        #S1 = ADVANCED_FACE('',(#S2),#S6,.T.);
        #S2 = FACE_BOUND('',#S3,.T.);
        #S3 = VERTEX_LOOP('',#S4);
        #S4 = VERTEX_POINT('',#S5);
        #S5 = CARTESIAN_POINT('',({x:?},0.,{pole:?}));
        #S6 = SPHERICAL_SURFACE('',#S7,{radius:?});
        #S7 = AXIS2_PLACEMENT_3D('',#S8,$,$);
        #S8 = CARTESIAN_POINT('',({x:?},0.,{z:?}));"
    )
    .replace("#S", &format!("#{prefix}"))
}

fn import_cavities(text: &str) -> Result<crate::StepDocument> {
    crate::StepReader::new(text, crate::StepOptions::default())?.transfer(&[15])
}

#[test]
fn analytic_spheres_require_containment_and_pairwise_clearance() -> Result<()> {
    let block = include_str!("../../tests/fixtures/hollow_block.step");
    let pair = |x: f64| {
        block.replace("#16,(#345)", "#16,(#345,#8020)").replace(
            "#345 = ORIENTED_CLOSED_SHELL('',*,#346,.F.);",
            &format!(
                "{}{} #345 = ORIENTED_CLOSED_SHELL('',*,#8000,.F.);
                #8020 = ORIENTED_CLOSED_SHELL('',*,#8010,.F.);",
                sphere(800, -0.75, 0.0, 0.5),
                sphere(801, x, 0.0, 0.5)
            ),
        )
    };
    let doc = import_cavities(&pair(0.75))?;
    assert_eq!(doc.model.body(doc.bodies[&15])?.regions.len(), 4);
    assert_eq!(doc.vertex_loops.len(), 2);
    for x in [0.0, 0.25, 1.5, 1.75] {
        assert!(import_cavities(&pair(x)).is_err(), "x={x}");
    }
    let reversed = pair(0.75).replace("#8000,.F.", "#8000,.T.");
    assert!(import_cavities(&reversed).is_err());
    Ok(())
}

#[test]
fn spherical_outer_with_offset_ball_or_capped_cylinder() -> Result<()> {
    let text = |inner: u32, radius| {
        CYLINDER.replace("#16,(#113)", "#8000,(#113)").replace(
            "#113 = ORIENTED_CLOSED_SHELL('',*,#114,.F.);",
            &format!(
                "{}{} #113 = ORIENTED_CLOSED_SHELL('',*,#{inner},.F.);",
                sphere(800, 0.0, 3.0, radius),
                sphere(801, 1.0, 3.0, 0.5)
            ),
        )
    };
    // The sphere centres are one unit apart and the inner radius is 0.5.
    import_cavities(&text(8010, 2.0))?;
    assert!(import_cavities(&text(8010, 1.5)).is_err());
    assert!(import_cavities(&text(8010, 1.25)).is_err());
    // The original cylinder has radius 3 and height 6. Its rim lies at
    // distance sqrt(18) from the new centre. A radius of 4 cannot contain it.
    import_cavities(&text(
        16,
        18.0_f64.sqrt() + 2.0 * Precision::DEFAULT.linear(),
    ))?;
    assert!(import_cavities(&text(16, 18.0_f64.sqrt())).is_err());
    assert!(import_cavities(&text(16, 4.0)).is_err());
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]
    #[test]
    fn arbitrary_frame_and_cavity_size(
        a in -2.0f64..2.0, b in -2.0f64..2.0,
        offset in -10.0f64..10.0, scale in 0.25f64..1.4,
    ) {
        let frame = Frame::new(
            Point3::new(-offset, offset, offset),
            Vec3::new(a, b, 1.0), Vec3::X, &Precision::DEFAULT,
        ).unwrap();
        let input = transform(CYLINDER, &frame, Vec3::ZERO, scale);
        let result = certify(&input);
        prop_assert!(result.is_ok(), "{result:?}");
        let offset = Vec3::new(-2.0,-2.0,0.0) * (1.0-scale);
        let result = certify(&transform(CONCAVE, &frame, offset, scale));
        prop_assert!(result.is_ok(), "{result:?}");
    }

    #[test]
    fn radial_clearance_near_precision(multiplier in -2.0f64..2.0) {
        let p = Precision::DEFAULT;
        let clearance = p.linear() * multiplier;
        let offset = ((3.0 - clearance).powi(2) - 0.25).sqrt() - 0.5;
        let text = transform(CYLINDER, &Frame::WORLD, Vec3::X * offset, 1.0);
        let result = certify(&text);
        if multiplier < 1.0 {
            prop_assert!(result.is_err());
        } else if multiplier > 1.5 {
            prop_assert!(result.is_ok());
        }
    }
}
