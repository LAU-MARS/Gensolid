//! AutoMate Onshape 32.0 transmit files use this precise embedded schema key.

use crate::import::parser_error;
use crate::schema::EmbeddedSchema;
use gensolid_core::{Error, Precision, Result};
use gensolid_math::Vec3;
use parasolid_core::brep::{BrepId, BrepModel, CurveKind, SurfaceKind};
use parasolid_core::schema::profiles;
use parasolid_core::{
    FieldDefinition, FieldType, FieldValue, RawNode, SchemaSource, TypeDefinition,
};
use std::collections::BTreeMap;

pub(crate) const KEY: &str = "SCH_3200170_32001_13006";

/// Combine reviewed 13006 definitions only. The general V13 table lacks TORUS.
/// The pinned dependency also publishes its V13 layout in the Onshape compound
/// profile. Use only that base declaration; the embedded edits come from this
/// file and the other profile's version and schema key never participate.
pub(crate) fn schema() -> Result<EmbeddedSchema> {
    let base = profiles::onshape_sch13006().map_err(parser_error)?;
    let compound = profiles::onshape_sch37102_13006().map_err(parser_error)?;
    let torus = compound
        .definitions()
        .find(|t| t.node_type == 54)
        .ok_or_else(|| Error::unimplemented("13006 torus definition unavailable"))?;
    let sweep = sweep_definition();
    Ok(EmbeddedSchema::from_13006(
        KEY,
        base.definitions().chain([torus, &sweep]),
    ))
}

/// Type 67, Siemens XT Format Reference (April 2008), printed pages 73–74.
/// Only the original 13006 declaration is accepted for checked swept faces.
pub(crate) fn sweep_definition() -> TypeDefinition {
    use FieldType::{Character, Double, Integer, PointerIndex, Vector};
    let fields = [
        ("local_id", Integer, 0),
        ("annotations", PointerIndex, 1019),
        ("owner_ref", PointerIndex, 1007),
        ("next_surface", PointerIndex, 1006),
        ("previous_surface", PointerIndex, 1006),
        ("indirect_owner", PointerIndex, 141),
        ("orientation", Character, 0),
        ("profile_curve", PointerIndex, 1008),
        ("sweep_direction", Vector, 0),
        ("scale", Double, 0),
    ]
    .into_iter()
    .map(|(name, field_type, pointer_class)| FieldDefinition {
        name: name.to_owned(),
        field_type,
        pointer_class,
        element_count: 0,
        transmitted: true,
    })
    .collect();
    TypeDefinition::from_fields(
        67,
        "SWEPT_SURF",
        "13006 profile sweep",
        fields,
        SchemaSource::Base,
    )
}

/// parasolid-core 0.3.7 maps topology but lacks a Sweep variant. Preserve the
/// original references until the topology and the geometry have both been checked.
#[derive(Default)]
pub(crate) struct Sweeps(BTreeMap<u32, (u32, Vec3)>);

impl Sweeps {
    pub(crate) fn read(nodes: &[RawNode]) -> Result<Self> {
        let mut sweeps = Self::default();
        for node in nodes.iter().filter(|node| node.node_type == 67) {
            let field = |name| {
                node.fields
                    .iter()
                    .find(|f| f.definition.name == name)
                    .map(|f| f.values.as_slice())
            };
            let (
                Some([FieldValue::PointerIndex(section)]),
                Some([FieldValue::Vector([Some(x), Some(y), Some(z)])]),
                Some([FieldValue::Double(scale)]),
            ) = (field("section"), field("sweep"), field("scale"))
            else {
                return Err(Error::parse("incomplete XT swept surface"));
            };
            let d = Vec3::new(*x, *y, *z);
            // Scale is optional internal metadata and has no role in S(u, v).
            if *section == 0 || !d.is_finite() || scale.is_some_and(|s| !s.is_finite()) {
                return Err(Error::parse("invalid XT swept surface fields"));
            }
            if sweeps.0.insert(node.index, (*section, d)).is_some() {
                return Err(Error::parse("duplicate XT swept surface node"));
            }
        }
        Ok(sweeps)
    }

    /// Resolve every missing swept carrier by exact node identity. Never accept
    /// a partial topology or any unaccounted-for source mapping diagnostic.
    pub(crate) fn resolve(
        &self,
        source: &BrepModel,
        precision: &Precision,
    ) -> Result<BTreeMap<BrepId, (BrepId, Vec3)>> {
        if source.complete
            && self.0.is_empty()
            && source.topology.valid
            && source.diagnostics.is_empty()
        {
            return Ok(BTreeMap::new());
        }
        let incomplete = || {
            Error::unimplemented(format!(
                "incomplete XT source mapping: {:?}",
                source.diagnostics
            ))
        };
        if source.schema_key != KEY
            || !source.topology.valid
            || self.0.is_empty()
            || source.diagnostics.len() != self.0.len()
        {
            return Err(incomplete());
        }
        let curves: BTreeMap<_, _> = source
            .curves
            .iter()
            .map(|c| (c.source.node_index, c))
            .collect();
        let surfaces: BTreeMap<_, _> = source
            .surfaces
            .iter()
            .map(|s| (s.source.node_index, s))
            .collect();
        let mut resolved = BTreeMap::new();
        for issue in &source.diagnostics {
            let index = issue.source.node_index;
            let carrier = surfaces.get(&index).ok_or_else(incomplete)?;
            if issue.code != "geometry.unsupported_surface"
                || issue.role != "surface"
                || issue.source.node_type != 67
                || issue.source != carrier.source
                || !matches!(&carrier.kind, SurfaceKind::Unsupported {type_name} if type_name == "SWEPT_SURF")
            {
                return Err(incomplete());
            }
            let &(profile, direction) = self.0.get(&index).ok_or_else(incomplete)?;
            let curve = curves
                .get(&profile)
                .ok_or_else(|| Error::parse("missing XT sweep section curve"))?;
            if !matches!(
                curve.kind,
                CurveKind::Line { .. }
                    | CurveKind::Circle { .. }
                    | CurveKind::Ellipse { .. }
                    | CurveKind::Nurbs(_)
            ) {
                return Err(Error::unimplemented(
                    "unsupported XT sweep section geometry",
                ));
            }
            if (direction.length() - 1.0).abs() > precision.angular() {
                return Err(Error::invalid_argument(
                    "XT sweep direction is not a unit vector",
                ));
            }
            if resolved.insert(carrier.id, (curve.id, direction)).is_some() {
                return Err(incomplete());
            }
        }
        Ok(resolved)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{XtStatus, read_bytes, validity_report_bytes};
    use gensolid_geom::Surface;

    // Synthetic text fixture in 13006 base field order. Its side face translates
    // a circular section two units along Z. Both caps are trimmed by ring edges.
    fn cylinder() -> String {
        let p = Precision::DEFAULT;
        format!(
            "T7 3200170{len} {KEY}227 0 \
             12 255 1 25 0 0 0 0 0 0 {size} {linear} 0 0 0 1 0 1 1 0 20 21 0 2 13 0 \
             19 255 2 1 0 1 3 0 4 V19 3 2 0 1 0 2 5 S\
             13 255 4 3 0 0 0 0 0 0 2 6 13 5 4 0 0 0 6 0 0 3 0 \
             14 255 6 5 0 ?7 0 9 5 20 +0 0 7 0 4 14 7 6 0 ?8 6 11 5 22 +0 0 8 6 4 \
             14 8 7 0 ?0 7 12 5 23 +0 0 0 7 4 \
             15 255 9 8 0 15 6 10 15 10 9 0 16 6 0 15 11 10 0 17 7 0 15 12 11 0 18 8 0 \
             16 255 13 12 0 ?15 0 14 21 0 0 1 16 14 13 0 ?16 13 0 24 0 0 1 \
             17 255 15 0 9 15 15 0 17 13 0 0 +17 16 0 10 16 16 0 18 14 0 0 -\
             17 17 0 11 17 17 0 15 13 0 0 -17 18 0 12 18 18 0 16 14 0 0 +\
             67 255 20 14 0 6 22 0 0 +21 0 0 1 ?\
             31 255 21 15 0 13 24 0 0 +0 0 0 0 0 1 1 0 0 1 31 24 16 0 14 0 21 0 +0 0 2 0 0 1 1 0 0 1 \
             50 255 22 17 0 7 23 20 0 +0 0 0 0 0 -1 1 0 0 50 23 18 0 8 0 22 0 +0 0 2 0 0 1 1 0 0 1 0 ",
            len = KEY.len(),
            size = p.size(),
            linear = p.linear()
        )
    }

    #[test]
    fn checked_sweep_keeps_the_original_section_and_direction() -> Result<()> {
        let text = cylinder();
        let report = validity_report_bytes(text.as_bytes());
        assert_eq!(report.status, XtStatus::Checked, "{report:?}");
        assert_eq!(report.decoded_bodies, 1);
        let imported = read_bytes(text.as_bytes(), Precision::DEFAULT)?;
        assert_eq!(imported.schema, KEY);
        let model = imported.model;
        let mut swept = 0;
        for face in model.body_faces(imported.bodies[0])? {
            let id = model
                .face(face)?
                .surface
                .ok_or_else(|| Error::internal("missing face carrier"))?;
            if let Surface::Swept(s) = model.geom().surface(id)? {
                swept += 1;
                assert!((s.direction - Vec3::Z).length() <= Precision::DEFAULT.angular());
                assert!(matches!(
                    model.geom().curve(s.profile)?,
                    gensolid_geom::Curve::Circle(_)
                ));
            }
        }
        assert_eq!(swept, 1);
        Ok(())
    }

    #[test]
    fn exact_key_and_complete_surface_checks_are_mandatory() {
        let text = cylinder();
        for (from, to, status) in [
            (KEY, "SCH_3200171_32001_13006", XtStatus::UnsupportedSchema),
            (
                "67 255 20",
                "67 10 CCCCCCCCCCZ20",
                XtStatus::UnsupportedSchema,
            ),
            ("+21 0 0 1 ?", "+22 0 0 1 ?", XtStatus::Invalid),
            ("+21 0 0 1 ?", "+21 0 0 2 ?", XtStatus::Invalid),
            // Unit direction, but the second ring lies off the translated surface.
            ("+21 0 0 1 ?", "+21 1 0 0 ?", XtStatus::Invalid),
        ] {
            let bad = text.replace(from, to);
            assert_eq!(validity_report_bytes(bad.as_bytes()).status, status, "{to}");
            assert!(read_bytes(bad.as_bytes(), Precision::DEFAULT).is_err());
        }
    }

    #[test]
    fn extension_names_cannot_create_a_body_or_geometry() -> Result<()> {
        let text = cylinder();
        let prefix = text
            .strip_suffix("1 0 ")
            .ok_or_else(|| Error::internal("missing terminator"))?;
        let extra = format!(
            "{prefix}205 1 4 BODY4 note1 x0 0 1 d25 100 \
             206 5 5 PLANE4 note5 owner1007 0 4 next1006 0 8 previous1006 0 \
             15 geometric_owner141 0 5 sense0 0 1 c26 0 0 0 0 +1 0 "
        );
        let imported = read_bytes(extra.as_bytes(), Precision::DEFAULT)?;
        assert_eq!(imported.bodies.len(), 1);
        assert_eq!(imported.model.geom().surface_count(), 3);
        // A face referencing that extension must be rejected.
        let bad = extra.replace("?8 6 11 5 22", "?8 6 11 5 26");
        assert!(read_bytes(bad.as_bytes(), Precision::DEFAULT).is_err());
        Ok(())
    }

    #[test]
    fn every_part_of_a_multipart_stream_must_validate() -> Result<()> {
        let text = cylinder();
        let prefix = text
            .strip_suffix("1 0 ")
            .ok_or_else(|| Error::internal("missing terminator"))?;
        let p = Precision::DEFAULT;
        // A separate sphere shares the already-declared topology schemas.
        let pair = format!(
            "{prefix}12 26 7 0 0 0 0 0 0 {} {} 0 0 0 1 0 1 1 0 32 0 0 27 0 0 \
             19 27 1 0 26 28 0 29 V19 28 2 0 26 0 27 30 S\
             13 29 3 0 0 0 0 0 0 27 31 13 30 4 0 0 0 31 0 0 28 0 \
             14 31 5 0 ?0 0 0 30 32 +0 0 0 0 29 \
             53 255 32 6 0 31 0 0 0 +7 0 0 1 0 0 1 1 0 0 1 0 ",
            p.size(),
            p.linear()
        );
        assert_eq!(read_bytes(pair.as_bytes(), p)?.bodies.len(), 2);
        let bad = pair.replace("+7 0 0 1 ", "+7 0 0 -1 ");
        assert!(read_bytes(bad.as_bytes(), p).is_err());
        assert_eq!(
            validity_report_bytes(bad.as_bytes()).status,
            XtStatus::Invalid
        );
        Ok(())
    }
}
