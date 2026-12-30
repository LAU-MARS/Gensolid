//! AutoMate Onshape 32.0 transmit files use this precise embedded schema key.

use crate::import::parser_error;
use crate::schema::EmbeddedSchema;
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Point3, Vec3};
use parasolid_core::brep::{BrepId, BrepModel, CurveKind, SurfaceKind};
use parasolid_core::schema::profiles;
use parasolid_core::{
    FieldDefinition, FieldType, FieldValue, RawNode, SchemaSource, TypeDefinition,
};
use std::collections::BTreeMap;

pub(crate) const KEY: &str = "SCH_3200170_32001_13006";

type Table = BTreeMap<u16, TypeDefinition>;

/// Share the wire table, never the schema-key policy or the role assignment,
/// with the preview reader. The extra profiles supply only their reviewed
/// 13006 declarations, never their producer keys or later embedded edits.
pub(crate) fn definitions() -> std::result::Result<&'static Table, parasolid_core::ParseError> {
    use std::sync::OnceLock;
    static BASE: OnceLock<std::result::Result<Table, parasolid_core::ParseError>> = OnceLock::new();
    BASE.get_or_init(|| {
        let mut types: Table = profiles::onshape_sch13006()?
            .definitions()
            .map(|d| (d.node_type, d.clone()))
            .collect();
        // TORUS, BLENDED_EDGE, BLEND_BOUND, OFFSET_SURF and SPUN_SURF.
        // XT Format Reference (April 2008), printed pp. 60–66 and 74–76.
        for profile in profiles::icad_legacy_13006()? {
            for d in profile
                .definitions()
                .filter(|d| matches!(d.node_type, 54 | 56 | 59 | 60 | 68))
            {
                types.entry(d.node_type).or_insert_with(|| d.clone());
            }
        }
        // The pinned profile uses the older printed node number for
        // CURVE_DATA. Qualify both attachment classes for this producer.
        for (owner, form) in [(125, 163), (135, 184)] {
            if let Some(field) = types
                .get_mut(&owner)
                .and_then(|d| d.fields.iter_mut().find(|f| f.name == "analytic_form"))
            {
                field.pointer_class = form;
            }
        }
        for d in extra_definitions() {
            types.insert(d.node_type, d);
        }
        Ok(types)
    })
    .as_ref()
    .map_err(Clone::clone)
}

pub(crate) fn schema() -> Result<EmbeddedSchema> {
    let types = definitions().map_err(parser_error)?;
    Ok(EmbeddedSchema::from_13006(KEY, types.values()))
}

fn declaration(kind: u16, name: &str, layout: &[(&str, FieldType, u16)]) -> TypeDefinition {
    let fields = layout
        .iter()
        .map(|&(name, field_type, pointer_class)| FieldDefinition {
            name: name.into(),
            field_type,
            pointer_class,
            element_count: 0,
            transmitted: true,
        })
        .collect();
    TypeDefinition::from_fields(kind, name, "13006 base", fields, SchemaSource::Base)
}

/// XT Format Reference (April 2008), printed pp. 43–44, 72–74, 114–118.
/// For this key SURFACE_DATA (125) points to the two-vector descriptor
/// at 163, CURVE_DATA (135) to the three-vector descriptor at 184. The
/// node-number summary in that edition transposes the two labels. The
/// recorded turn bounds are a single XT interval, including null bounds.
/// Neither descriptor replaces the NURBS geometry of its owner.
fn extra_definitions() -> [TypeDefinition; 5] {
    use FieldType::{
        Character as C, Double as F, Integer as D, Interval as I, PointerIndex as P,
        UnsignedByte as U, Vector as V,
    };
    [
        declaration(
            67,
            "SWEPT_SURF",
            &[
                ("local_id", D, 0),
                ("annotations", P, 1019),
                ("owner_ref", P, 1007),
                ("next_surface", P, 1006),
                ("previous_surface", P, 1006),
                ("indirect_owner", P, 141),
                ("orientation", C, 0),
                ("profile_curve", P, 1008),
                ("sweep_direction", V, 0),
                ("scale", F, 0),
            ],
        ),
        declaration(
            90,
            "GROUP",
            &[
                ("local_id", D, 0),
                ("annotations", P, 1019),
                ("part", P, 1005),
                ("next_annotation", P, 1019),
                ("previous_annotation", P, 1019),
                ("group_kind", U, 0),
                ("first_member", P, 91),
            ],
        ),
        declaration(
            91,
            "MEMBER_OF_GROUP",
            &[
                ("reserved_id", D, 0),
                ("group", P, 90),
                ("entity", P, 1017),
                ("next_annotation", P, 1019),
                ("previous_annotation", P, 1019),
                ("next_member", P, 91),
                ("previous_member", P, 91),
            ],
        ),
        declaration(
            163,
            "HELIX_SU_FORM",
            &[
                ("axis_point", V, 0),
                ("axis_direction", V, 0),
                ("hand", C, 0),
                ("turns", I, 0),
                ("pitch", F, 0),
                ("gap", F, 0),
                ("tolerance", F, 0),
            ],
        ),
        declaration(
            184,
            "HELIX_CU_FORM",
            &[
                ("axis_point", V, 0),
                ("axis_direction", V, 0),
                ("reference_point", V, 0),
                ("hand", C, 0),
                ("turns", I, 0),
                ("pitch", F, 0),
                ("tolerance", F, 0),
            ],
        ),
    ]
}

/// The AutoMate B limit on an INTERSECTION carries a single boundary
/// position. The source mapper consumes the type only to determine the
/// number of points and stores their values with the original node ID.
/// Adapt this one layout to its one-position decoder. Blend terminators
/// and two-position singular limits have independent semantics.
pub(crate) fn prepare_boundary_points(nodes: &mut [RawNode]) {
    let mut limits = std::collections::BTreeSet::new();
    for node in nodes.iter().filter(|n| n.node_type == 38) {
        for field in &node.fields {
            if matches!(field.definition.name.as_str(), "start" | "end")
                && let [FieldValue::PointerIndex(index)] = field.values.as_slice()
            {
                limits.insert(*index);
            }
        }
    }
    for node in nodes
        .iter_mut()
        .filter(|n| n.node_type == 41 && limits.contains(&n.index))
    {
        let point = node.fields.iter().find(|f| f.definition.name == "hvec");
        if let Some([FieldValue::IntersectionPoint([Some(x), Some(y), Some(z)])]) =
            point.map(|f| f.values.as_slice())
            && x.is_finite()
            && y.is_finite()
            && z.is_finite()
            && let Some(kind) = node.fields.iter_mut().find(|f| f.definition.name == "type")
            && let [FieldValue::Character(code)] = kind.values.as_mut_slice()
            && *code == b'B'
        {
            *code = b'L';
        }
    }
}

pub(crate) fn audit_descriptors(nodes: &[RawNode]) -> Result<()> {
    let mut forms = BTreeMap::new();
    for n in nodes {
        let values = |name| {
            n.fields
                .iter()
                .find(|f| f.definition.name == name)
                .map(|f| f.values.as_slice())
        };
        match n.node_type {
            60 => match values("check_state") {
                Some([FieldValue::Character(b'U' | b'V')]) => {}
                Some([FieldValue::Character(b'T')]) => {
                    return Err(Error::invalid_argument("XT offset is marked invalid"));
                }
                _ => return Err(Error::unimplemented("unknown XT offset check state")),
            },
            163 | 184 => {
                if !matches!(values("hand"), Some([FieldValue::Character(b'+' | b'-')])) {
                    return Err(Error::invalid_argument("invalid XT helix handedness"));
                }
                forms.insert(n.index, n.node_type);
            }
            _ => {}
        }
    }
    if forms.is_empty() {
        return Ok(());
    }
    // The two descriptors have different layouts. Verify the reference on
    // the owning data record before metadata is separated from geometry.
    for n in nodes.iter().filter(|n| matches!(n.node_type, 125 | 135)) {
        for f in n
            .fields
            .iter()
            .filter(|f| f.definition.name == "analytic_form")
        {
            let [FieldValue::PointerIndex(id)] = f.values.as_slice() else {
                return Err(Error::parse("invalid XT form pointer"));
            };
            if *id == 0 {
                continue;
            }
            if n.definition.source != SchemaSource::EmbeddedUnchanged {
                return Err(Error::unimplemented("edited XT helical form attachment"));
            }
            let expected = if n.node_type == 125 { 163 } else { 184 };
            if forms.remove(id) != Some(expected) {
                return Err(Error::parse("XT helix descriptor does not match its owner"));
            }
        }
    }
    if !forms.is_empty() {
        return Err(Error::parse("unattached XT helix descriptor"));
    }
    Ok(())
}

/// Additional procedural records not carried by parasolid-core 0.3.7.
/// Sweeps are left opaque and a blend's two LIMIT records are only IDs.
#[derive(Default)]
pub(crate) struct Sweeps {
    profiles: BTreeMap<u32, (u32, Vec3)>,
    terminations: BTreeMap<u32, Point3>,
    charts: BTreeMap<u32, (f64, f64)>,
}

impl Sweeps {
    pub(crate) fn read(nodes: &[RawNode]) -> Result<Self> {
        let mut sweeps = Self::default();
        if nodes.iter().any(|n| n.node_type == 56) {
            // The B-rep mapper keeps the ordered chart points but drops
            // the origin and multiplier of the first chord coordinate.
            for chart in nodes.iter().filter(|n| n.node_type == 40) {
                let scalar = |name| {
                    chart.fields.iter().find_map(|f| match f.values.as_slice() {
                        [FieldValue::Double(value)] if f.definition.name == name => *value,
                        _ => None,
                    })
                };
                if let (Some(origin), Some(scale)) =
                    (scalar("base_parameter"), scalar("base_scale"))
                    && sweeps.charts.insert(chart.index, (origin, scale)).is_some()
                {
                    return Err(Error::parse("duplicate XT spine chart"));
                }
            }
            for n in nodes.iter().filter(|n| n.node_type == 41) {
                let field = |name| {
                    n.fields
                        .iter()
                        .find(|f| f.definition.name == name)
                        .map(|f| f.values.as_slice())
                };
                if let (
                    Some([FieldValue::Character(b'T' | b'L')]),
                    Some([FieldValue::IntersectionPoint([Some(x), Some(y), Some(z)])]),
                ) = (field("type"), field("hvec"))
                {
                    let q = Point3::new(*x, *y, *z);
                    if !q.is_finite() || sweeps.terminations.insert(n.index, q).is_some() {
                        return Err(Error::parse("invalid or duplicate XT spine terminator"));
                    }
                }
            }
        }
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
            if sweeps.profiles.insert(node.index, (*section, d)).is_some() {
                return Err(Error::parse("duplicate XT swept surface node"));
            }
        }
        Ok(sweeps)
    }

    pub(crate) fn chart(&self, id: u32) -> Result<(f64, f64)> {
        self.charts
            .get(&id)
            .copied()
            .ok_or_else(|| Error::unimplemented("missing XT spine chart coordinate"))
    }

    pub(crate) fn termination(&self, id: u32) -> Result<Point3> {
        self.terminations
            .get(&id)
            .copied()
            .ok_or_else(|| Error::unimplemented("missing XT blend terminator"))
    }

    /// Resolve every missing swept carrier by exact node identity. Never accept
    /// a partial topology or any unaccounted-for source mapping diagnostic.
    pub(crate) fn resolve(
        &self,
        source: &BrepModel,
        precision: &Precision,
    ) -> Result<BTreeMap<BrepId, (BrepId, Vec3)>> {
        if source.complete
            && self.profiles.is_empty()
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
            || self.profiles.is_empty()
            || source.diagnostics.len() != self.profiles.len()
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
            let &(profile, direction) = self.profiles.get(&index).ok_or_else(incomplete)?;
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

    #[test]
    fn procedural_cylinders_preserve_axis_and_oriented_offset() -> Result<()> {
        let source = cylinder();
        let swept = "67 255 20 14 0 6 22 0 0 +21 0 0 1 ?";
        let spin = source.replace(
            swept,
            "68 255 20 14 0 6 22 0 0 +25 0 0 0 0 0 1 ????1 0 0 ?\
             134 255 25 19 0 1 0 0 0 +26 0 136 255 26 1 2 3 2 5 FFF2 27 28 29 \
             45 255 6 27 1 0 2 1 0 0 127 255 2 28 2 2 128 255 2 29 0 1 ",
        );
        let offset = source.replace(
            swept,
            "60 255 20 14 0 6 22 0 0 -UF25 -.25 ?\
             51 255 25 19 0 1 0 0 0 -0 0 0 0 0 1 .75 1 0 0 ",
        );
        let p = Precision::DEFAULT;
        for (text, spun) in [(&spin, true), (&offset, false)] {
            let imported = read_bytes(text.as_bytes(), p)?;
            let mut seen = 0;
            for id in imported.model.body_faces(imported.bodies[0])? {
                let face = imported.model.face(id)?;
                let sid = face
                    .surface
                    .ok_or_else(|| Error::internal("missing cylinder surface"))?;
                match imported.model.geom().surface(sid)? {
                    Surface::Spun(s) if spun => {
                        assert!((s.axis_direction - Vec3::Z).length() <= p.angular());
                        seen += 1;
                    }
                    Surface::Cylinder(c) if !spun => {
                        assert!((c.radius() - 1.).abs() <= p.solver());
                        seen += 1;
                    }
                    _ => {}
                }
            }
            assert_eq!(seen, 1);
        }
        for bad in [
            spin.replace("+25 0 0 0 0 0 1", "+25 0 0 0 0 0 2"),
            offset.replace("-UF25", "+UF25"),
            offset.replace("-UF25", "-TF25"),
            offset.replace("-.25", ".25"),
        ] {
            assert!(read_bytes(bad.as_bytes(), p).is_err());
        }
        Ok(())
    }

    #[test]
    fn helical_descriptors_use_intervals_and_match_their_owner() -> Result<()> {
        let source = cylinder();
        let prefix = source
            .strip_suffix("1 0 ")
            .ok_or_else(|| Error::internal("missing XT terminator"))?;
        let text = format!(
            "{prefix}135 255 25 2 26 184 255 26 0 0 0 0 0 1 1 0 0 +0 2 1 ?\
            90 255 27 24 0 1 0 0 2 28 91 255 28 0 27 1 0 0 0 0 1 0 "
        );
        let provider = schema()?;
        let doc = parasolid_core::parse_xt(
            text.as_bytes(),
            &provider,
            parasolid_core::DocumentLimits::default(),
        )
        .map_err(parser_error)?;
        let helix = doc
            .nodes
            .iter()
            .find(|n| n.node_type == 184)
            .ok_or_else(|| Error::internal("no XT helix descriptor"))?;
        assert!(helix.fields.iter().any(|f| {
            matches!(f.values.as_slice(), [FieldValue::Interval([Some(a), Some(b)])]
                if a.abs() <= Precision::DEFAULT.solver()
                    && (*b - 2.).abs() <= Precision::DEFAULT.solver())
        }));
        assert_eq!(
            read_bytes(text.as_bytes(), Precision::DEFAULT)?
                .bodies
                .len(),
            1
        );
        for bad in [
            text.replace("2 26 184", "2 27 184"),
            text.replace("+0 2 1 ?", "?0 2 1 ?"),
            text.replace("184 255", "184 7 CCCCCCCZ"),
        ] {
            assert!(read_bytes(bad.as_bytes(), Precision::DEFAULT).is_err());
        }
        Ok(())
    }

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
