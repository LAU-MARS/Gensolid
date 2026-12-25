//! Transactional session entry points for owned surfaces and checked topology edits.
use super::*;
use gensolid_geom::BSurface;
use gensolid_topo::FaceId;

/// Tags created by a checked bounded-sheet cut.
#[derive(Clone, Debug)]
pub struct FaceSplit {
    /// Newly created body; the source is retained.
    pub body: Tag,
    /// Replacement faces.
    pub faces: [Tag; 2],
    /// Shared intersection edge.
    pub intersection: Tag,
}

impl Session {
    fn staged<T>(&mut self, edit: impl FnOnce(&mut Self) -> Result<T>) -> Result<T> {
        let mut staged = self.clone();
        let result = edit(&mut staged)?;
        *self = staged;
        Ok(result)
    }
    fn face_id(&self, tag: Tag) -> Result<FaceId> {
        match self.entity(tag)? {
            EntityRef::Face(id) => Ok(id),
            _ => Err(Error::new(
                ErrorCode::WrongEntityClass,
                "expected a face tag",
            )),
        }
    }
    fn body_tags(&mut self, bodies: Vec<BodyId>) -> Result<Vec<Tag>> {
        self.ensure_tag_capacity(bodies.len())?;
        bodies
            .into_iter()
            .map(|b| self.tag(EntityRef::Body(b)))
            .collect()
    }
    /// Create a checked regular graph sheet from owned NURBS data.
    pub fn body_create_sheet_surface(&mut self, surface: &BSurface) -> Result<Tag> {
        self.staged(|s| {
            let b = gensolid_modeling::body_create_sheet_surface(&mut s.model, surface)?;
            s.tag(EntityRef::Body(b))
        })
    }
    /// Construct a surface using a borrowed backend and publish a checked sheet.
    pub fn body_create_sheet_backend(
        &mut self,
        backend: &dyn GeometryBackend,
        request: &SurfaceConstruction,
    ) -> Result<Tag> {
        self.staged(|s| {
            let b = gensolid_modeling::body_create_sheet_backend(&mut s.model, backend, request)?;
            s.tag(EntityRef::Body(b))
        })
    }
    /// Make a directional solid prism from a regular graph patch, retaining curved faces.
    pub fn body_create_solid_surface_prism(
        &mut self,
        surface: &BSurface,
        height: f64,
    ) -> Result<Tag> {
        self.staged(|s| {
            let b =
                gensolid_modeling::body_create_solid_surface_prism(&mut s.model, surface, height)?;
            s.tag(EntityRef::Body(b))
        })
    }
    /// Construct a regular surface via a borrowed provider, then make a checked prism.
    pub fn body_create_solid_backend_prism(
        &mut self,
        backend: &dyn GeometryBackend,
        request: &SurfaceConstruction,
        height: f64,
    ) -> Result<Tag> {
        self.staged(|s| {
            if backend.precision() != *s.model.precision() {
                return Err(Error::invalid_argument(
                    "backend and session precisions differ",
                ));
            }
            let surface = backend.construct_surface(request)?;
            let b =
                gensolid_modeling::body_create_solid_surface_prism(&mut s.model, &surface, height)?;
            s.tag(EntityRef::Body(b))
        })
    }
    /// Copy all faces into separately checked sheets.
    pub fn body_extract_sheets(&mut self, body: Tag) -> Result<Vec<Tag>> {
        self.staged(|s| {
            let id = s.body_id(body)?;
            let out = gensolid_modeling::body_extract_sheets(&mut s.model, id)?;
            s.body_tags(out)
        })
    }
    /// Sew oriented planar sheets into a convex solid; source sheets remain valid.
    pub fn body_sew_sheets(&mut self, sheets: &[Tag]) -> Result<Tag> {
        self.staged(|s| {
            let ids = sheets
                .iter()
                .map(|&b| s.body_id(b))
                .collect::<Result<Vec<_>>>()?;
            let b = gensolid_modeling::body_sew_sheets(&mut s.model, &ids)?;
            s.tag(EntityRef::Body(b))
        })
    }
    /// Create a subdivided copy of a body, propagating edge splits to neighboring faces.
    pub fn body_split_face_isoparametric(
        &mut self,
        body: Tag,
        face: Tag,
        constant_u: bool,
        fraction: f64,
    ) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let f = s.face_id(face)?;
            let out = gensolid_modeling::body_split_face_isoparametric(
                &mut s.model,
                b,
                f,
                constant_u,
                fraction,
            )?;
            s.tag(EntityRef::Body(out))
        })
    }
    /// Cut a ruled NURBS face with a bounded planar face. Uses a borrowed backend
    /// for candidate generation when present, with independent kernel validation.
    pub fn body_split_face_by_sheet(
        &mut self,
        body: Tag,
        face: Tag,
        tool: Tag,
        backend: Option<&dyn GeometryBackend>,
    ) -> Result<FaceSplit> {
        self.body_split_face_by_sheet_with_options(
            body,
            face,
            tool,
            backend,
            gensolid_modeling::SheetCutOptions::default(),
        )
    }
    /// Explicitly enable certified complete rational Bezier extrusion cuts.
    /// Positive weights, one profile span, an affine planar tool patch and strict
    /// transversality are required;
    /// partial, tangent, trimmed or unsupported carriers are refused. Provider
    /// curves never replace independent kernel checks, and failure publishes no tags.
    pub fn body_split_face_by_sheet_with_options(
        &mut self,
        body: Tag,
        face: Tag,
        tool: Tag,
        backend: Option<&dyn GeometryBackend>,
        options: gensolid_modeling::SheetCutOptions,
    ) -> Result<FaceSplit> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let f = s.face_id(face)?;
            let tool = s.face_id(tool)?;
            let out = gensolid_modeling::body_split_face_by_sheet_with_options(
                &mut s.model,
                b,
                f,
                tool,
                backend,
                options,
            )?;
            s.ensure_tag_capacity(4)?;
            Ok(FaceSplit {
                body: s.tag(EntityRef::Body(out.body))?,
                faces: [
                    s.tag(EntityRef::Face(out.faces[0]))?,
                    s.tag(EntityRef::Face(out.faces[1]))?,
                ],
                intersection: s.tag(EntityRef::Edge(out.intersection))?,
            })
        })
    }
    /// Cut a continuous rational extrusion across its profile knot spans.
    /// The complete crossing is independently certified against the original
    /// carrier, which both replacement faces retain. One spatial edge is shared
    /// by their opposite fins; internal knots retain all certified span seams.
    /// The edge may be reparameterized span by span into a stable common domain,
    /// so edge parameters need not equal the carrier's profile U/V; use the fin
    /// parameter curves for that mapping. The carrier's knots and weights are
    /// unchanged, and C0 output refinement does not permit source discontinuities.
    /// Partial, tangent, discontinuous or already-trimmed targets are refused.
    /// Failure leaves the source geometry, topology and session tags unchanged.
    pub fn body_split_face_by_sheet_multispan(
        &mut self,
        body: Tag,
        face: Tag,
        tool: Tag,
        backend: Option<&dyn GeometryBackend>,
    ) -> Result<FaceSplit> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let f = s.face_id(face)?;
            let tool = s.face_id(tool)?;
            let out = gensolid_modeling::body_split_face_by_sheet_multispan(
                &mut s.model,
                b,
                f,
                tool,
                backend,
            )?;
            s.ensure_tag_capacity(4)?;
            Ok(FaceSplit {
                body: s.tag(EntityRef::Body(out.body))?,
                faces: [
                    s.tag(EntityRef::Face(out.faces[0]))?,
                    s.tag(EntityRef::Face(out.faces[1]))?,
                ],
                intersection: s.tag(EntityRef::Edge(out.intersection))?,
            })
        })
    }
    /// Regularized Boolean on planar (convex or non-convex, holed, cavitated, chained) or
    /// curved B-rep solids, returning one checked solid body tag per connected component.
    pub fn body_boolean(
        &mut self,
        a: Tag,
        b: Tag,
        operation: BooleanOperation,
    ) -> Result<Vec<Tag>> {
        self.staged(|s| {
            let a = s.body_id(a)?;
            let b = s.body_id(b)?;
            let out = gensolid_modeling::body_boolean(&mut s.model, a, b, operation)?;
            s.body_tags(out)
        })
    }
    /// General Boolean explicitly dispatching both planar and curved analytic/NURBS solids.
    pub fn body_boolean_general(
        &mut self,
        a: Tag,
        b: Tag,
        operation: BooleanOperation,
    ) -> Result<Vec<Tag>> {
        self.staged(|s| {
            let a = s.body_id(a)?;
            let b = s.body_id(b)?;
            let out = gensolid_modeling::body_boolean_general(&mut s.model, a, b, operation)?;
            s.body_tags(out)
        })
    }
    /// Non-manifold cellular Boolean partitioning two planar solids into one multi-region
    /// general body sharing internal partition faces.
    pub fn body_boolean_nonmanifold(&mut self, a: Tag, b: Tag) -> Result<Tag> {
        self.staged(|s| {
            let a = s.body_id(a)?;
            let b = s.body_id(b)?;
            let out = gensolid_modeling::body_boolean_nonmanifold(&mut s.model, a, b)?;
            s.tag(EntityRef::Body(out))
        })
    }
    /// Split a planar solid by a severing coplanar sheet into a multi-region general body.
    pub fn body_split_solid_by_sheet(&mut self, solid: Tag, sheet: Tag) -> Result<Tag> {
        self.staged(|s| {
            let solid = s.body_id(solid)?;
            let sheet = s.body_id(sheet)?;
            let out = gensolid_modeling::body_split_solid_by_sheet(&mut s.model, solid, sheet)?;
            s.tag(EntityRef::Body(out))
        })
    }
    /// Convex planar regularized Boolean, returned as bodies with disjoint interiors.
    /// Adjacent cells retain internal interfaces; this is not a fused boundary result.
    pub fn body_boolean_cells(
        &mut self,
        a: Tag,
        b: Tag,
        operation: BooleanOperation,
    ) -> Result<Vec<Tag>> {
        self.staged(|s| {
            let a = s.body_id(a)?;
            let b = s.body_id(b)?;
            let out = gensolid_modeling::body_boolean_cells(&mut s.model, a, b, operation)?;
            s.body_tags(out)
        })
    }
    /// Offset a planar or supported circular cylindrical NURBS sheet through a provider.
    /// The complete output is independently certified before checked topology is published.
    pub fn body_offset_sheet_backend(
        &mut self,
        body: Tag,
        backend: &dyn GeometryBackend,
        distance: f64,
    ) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let out =
                gensolid_modeling::body_offset_sheet_backend(&mut s.model, b, backend, distance)?;
            s.tag(EntityRef::Body(out))
        })
    }
    /// Offset a simple convex planar solid with unchanged face incidence.
    pub fn body_offset_planar(&mut self, body: Tag, distance: f64) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let out = gensolid_modeling::body_offset_planar(&mut s.model, b, distance)?;
            s.tag(EntityRef::Body(out))
        })
    }
    /// Remove one planar face and offset the remaining faces inward with a connected rim.
    pub fn body_shell_planar(&mut self, body: Tag, remove: Tag, thickness: f64) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let f = s.face_id(remove)?;
            let out = gensolid_modeling::body_shell_planar(&mut s.model, b, f, thickness)?;
            s.tag(EntityRef::Body(out))
        })
    }
    /// Create a closed hollow planar solid with a finite empty cavity region.
    pub fn body_hollow_planar(&mut self, body: Tag, thickness: f64) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let out = gensolid_modeling::body_hollow_planar(&mut s.model, b, thickness)?;
            s.tag(EntityRef::Body(out))
        })
    }

    /// Create a checked solid right circular cylinder from `z = 0` to `z = height` in `basis`.
    pub fn body_create_solid_cylinder(
        &mut self,
        radius: f64,
        height: f64,
        basis: Option<&Axis2>,
    ) -> Result<Tag> {
        self.staged(|s| {
            let frame = s.basis_frame(basis)?;
            let b = gensolid_modeling::body_create_solid_cylinder(
                &mut s.model,
                radius,
                height,
                &frame,
            )?;
            s.tag(EntityRef::Body(b))
        })
    }

    /// Create a checked solid cone or frustum from `z = 0` (`bottom_radius`) to `z = height`
    /// (`top_radius`) in `basis`. One radius may be zero for a pointed cone.
    pub fn body_create_solid_cone(
        &mut self,
        bottom_radius: f64,
        top_radius: f64,
        height: f64,
        basis: Option<&Axis2>,
    ) -> Result<Tag> {
        self.staged(|s| {
            let frame = s.basis_frame(basis)?;
            let b = gensolid_modeling::body_create_solid_cone(
                &mut s.model,
                bottom_radius,
                top_radius,
                height,
                &frame,
            )?;
            s.tag(EntityRef::Body(b))
        })
    }

    /// Create a checked solid sphere centred at `basis.location` (or the world origin).
    pub fn body_create_solid_sphere(&mut self, radius: f64, basis: Option<&Axis2>) -> Result<Tag> {
        self.staged(|s| {
            let frame = s.basis_frame(basis)?;
            let b = gensolid_modeling::body_create_solid_sphere(&mut s.model, radius, &frame)?;
            s.tag(EntityRef::Body(b))
        })
    }

    /// Create a checked solid ring torus (`major_radius > minor_radius`) in `basis`.
    pub fn body_create_solid_torus(
        &mut self,
        major_radius: f64,
        minor_radius: f64,
        basis: Option<&Axis2>,
    ) -> Result<Tag> {
        self.staged(|s| {
            let frame = s.basis_frame(basis)?;
            let b = gensolid_modeling::body_create_solid_torus(
                &mut s.model,
                major_radius,
                minor_radius,
                &frame,
            )?;
            s.tag(EntityRef::Body(b))
        })
    }

    /// Revolve a general simple `(r, z)` polygon (including concave profiles and on-axis
    /// vertices `r == 0`) about `basis` Z by `angle` radians in `(0, 2π]`.
    pub fn body_create_solid_revolution_general(
        &mut self,
        profile: &[[f64; 2]],
        angle: f64,
        basis: Option<&Axis2>,
    ) -> Result<Tag> {
        self.staged(|s| {
            let frame = s.basis_frame(basis)?;
            let b = gensolid_modeling::body_create_solid_revolution_general(
                &mut s.model,
                &profile_points(profile),
                angle,
                &frame,
            )?;
            s.tag(EntityRef::Body(b))
        })
    }

    /// Sweep a simple planar polygon along a smooth `BCurve` spine using a double-reflection
    /// Rotation-Minimizing Frame (RMF), rejecting curvature self-intersections.
    pub fn body_create_solid_sweep_rmf(
        &mut self,
        profile: &[[f64; 2]],
        spine: &BCurve,
        basis: Option<&Axis2>,
    ) -> Result<Tag> {
        self.staged(|s| {
            let frame = s.basis_frame(basis)?;
            let b = gensolid_modeling::body_create_solid_sweep_rmf(
                &mut s.model,
                &profile_points(profile),
                spine,
                &frame,
            )?;
            s.tag(EntityRef::Body(b))
        })
    }

    /// Create a checked smooth solid loft across two or more closed planar `BCurve` section
    /// loops, unifying degrees and knot vectors automatically.
    pub fn body_create_solid_smooth_loft(&mut self, sections: &[Vec<BCurve>]) -> Result<Tag> {
        self.staged(|s| {
            let b = gensolid_modeling::body_create_solid_smooth_loft(&mut s.model, sections)?;
            s.tag(EntityRef::Body(b))
        })
    }

    /// Split a bounded straight or curved edge (`Line`, `Circle` arc, `Ellipse` arc, or
    /// clamped `BCurve`) while preserving all co-edge, wire, and UV `FinGeometry` uses.
    pub fn edge_split_trimmed(&mut self, edge: Tag, fraction: f64) -> Result<EdgeSplit> {
        self.staged(|s| {
            let id = s.edge_id(edge)?;
            s.ensure_tag_capacity(2)?;
            let split = gensolid_modeling::edge_split_trimmed(&mut s.model, id, fraction)?;
            Ok(EdgeSplit {
                original_edge: edge,
                new_edge: s.tag(EntityRef::Edge(split.new_edge))?,
                vertex: s.tag(EntityRef::Vertex(split.vertex))?,
            })
        })
    }

    /// Split a planar or already-trimmed NURBS face by a transverse cutting plane `cutter`.
    pub fn body_split_face_general(
        &mut self,
        body: Tag,
        face: Tag,
        cutter: &Axis2,
    ) -> Result<FaceSplit> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let f = s.face_id(face)?;
            let plane = Plane::new(s.basis_frame(Some(cutter))?);
            let out = gensolid_modeling::body_split_face_general(&mut s.model, b, f, &plane)?;
            s.ensure_tag_capacity(4)?;
            Ok(FaceSplit {
                body: s.tag(EntityRef::Body(out.body))?,
                faces: [
                    s.tag(EntityRef::Face(out.faces[0]))?,
                    s.tag(EntityRef::Face(out.faces[1]))?,
                ],
                intersection: s.tag(EntityRef::Edge(out.intersection))?,
            })
        })
    }

    /// Chamfer one or more convex edges of a planar solid or circular cylinder cap by
    /// symmetric setback `distance`.
    pub fn body_chamfer_edges(&mut self, body: Tag, edges: &[Tag], distance: f64) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let eids = edges
                .iter()
                .map(|&e| s.edge_id(e))
                .collect::<Result<Vec<_>>>()?;
            let out = gensolid_modeling::body_chamfer_edges(&mut s.model, b, &eids, distance)?;
            s.tag(EntityRef::Body(out))
        })
    }

    /// Fillet one or more convex edges of a planar solid or circular cylinder cap with
    /// constant rolling-ball `radius`.
    pub fn body_fillet_edges(&mut self, body: Tag, edges: &[Tag], radius: f64) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let eids = edges
                .iter()
                .map(|&e| s.edge_id(e))
                .collect::<Result<Vec<_>>>()?;
            let out = gensolid_modeling::body_fillet_edges(&mut s.model, b, &eids, radius)?;
            s.tag(EntityRef::Body(out))
        })
    }

    /// Extract any single face (planar, analytic curved, or NURBS) of a solid or sheet into
    /// an independent checked sheet body.
    pub fn body_extract_face_sheet(&mut self, body: Tag, face: Tag) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let f = s.face_id(face)?;
            let out = gensolid_modeling::body_extract_face_sheet(&mut s.model, b, f)?;
            s.tag(EntityRef::Body(out))
        })
    }

    /// Offset a checked planar, analytic curved, or smooth NURBS sheet along its face normal.
    pub fn body_offset_sheet_general(&mut self, sheet: Tag, distance: f64) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(sheet)?;
            let out = gensolid_modeling::body_offset_sheet_general(&mut s.model, b, distance)?;
            s.tag(EntityRef::Body(out))
        })
    }

    /// Offset all supporting surfaces of a checked planar or analytic curved solid.
    pub fn body_offset_solid(&mut self, body: Tag, distance: f64) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let out = gensolid_modeling::body_offset_solid(&mut s.model, b, distance)?;
            s.tag(EntityRef::Body(out))
        })
    }

    /// Hollow a checked planar or analytic curved solid into a closed wall with an internal
    /// empty cavity region.
    pub fn body_hollow_solid(&mut self, body: Tag, thickness: f64) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let out = gensolid_modeling::body_hollow_solid(&mut s.model, b, thickness)?;
            s.tag(EntityRef::Body(out))
        })
    }

    /// Shell a checked solid by opening one or more faces and offsetting all remaining faces
    /// inward by `thickness`.
    pub fn body_shell_solid(
        &mut self,
        body: Tag,
        open_faces: &[Tag],
        thickness: f64,
    ) -> Result<Tag> {
        self.staged(|s| {
            let b = s.body_id(body)?;
            let fids = open_faces
                .iter()
                .map(|&f| s.face_id(f))
                .collect::<Result<Vec<_>>>()?;
            let out = gensolid_modeling::body_shell_solid(&mut s.model, b, &fids, thickness)?;
            s.tag(EntityRef::Body(out))
        })
    }

    /// Tessellate a checked planar or curved B-rep body into a watertight output-only triangle
    /// mesh with certified chordal deviation bound.
    pub fn body_tessellate(&self, body: Tag, chord_tolerance: Tolerance) -> Result<Tessellation> {
        gensolid_mesh::body_tessellate(&self.model, self.body_id(body)?, chord_tolerance)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn failed_staged_edit_restores_geometry_topology_and_tags() {
        fn require_send<T: Send>() {}
        require_send::<Session>();
        let mut session = Session::start(SessionOptions::default());
        let original = session.body_create_solid_block(2., 3., 4., None).unwrap();
        let original_faces = session.body_ask_faces(original).unwrap();
        let mut control = session.clone();
        let result: Result<()> = session.staged(|s| {
            let body = s.body_create_solid_block(3., 4., 5., None)?;
            s.body_ask_faces(body)?;
            Err(Error::unimplemented(
                "injected failure after topology and tag allocation",
            ))
        });
        assert_eq!(result.unwrap_err().code(), ErrorCode::Unimplemented);
        assert_eq!(session.entities, control.entities);
        assert_eq!(session.tags, control.tags);
        assert_eq!(
            session.model.bodies().count(),
            control.model.bodies().count()
        );
        assert_eq!(session.body_ask_faces(original).unwrap(), original_faces);
        assert!(session.body_check(original).unwrap().is_empty());

        // A successful follow-up receives exactly the IDs of a session that never
        // attempted the failed operation, including geometry and arena allocation.
        let next = session.body_create_solid_block(1., 2., 3., None).unwrap();
        let expected = control.body_create_solid_block(1., 2., 3., None).unwrap();
        assert_eq!(next, expected);
        assert_eq!(
            session.body_ask_faces(next).unwrap(),
            control.body_ask_faces(expected).unwrap()
        );
        assert_eq!(session.entities, control.entities);
        for &entity in &session.entities {
            let EntityRef::Face(id) = entity else {
                continue;
            };
            assert_eq!(
                session.model.face(id).unwrap().surface,
                control.model.face(id).unwrap().surface
            );
        }
    }

    #[test]
    fn curved_primitives_booleans_blends_shells_and_tessellation_pipeline_with_rollback() {
        use std::f64::consts::PI;

        let p = Precision::DEFAULT;
        let mut s = Session::start(SessionOptions { precision: p });

        // 1. Curved primitives + curved Boolean hole + tessellation:
        let block = s.body_create_solid_block(4.0, 4.0, 2.0, None).unwrap();
        let drill_axis = Axis2 {
            location: [0.0, 0.0, -1.5],
            axis: [0.0, 0.0, 1.0],
            ref_direction: [1.0, 0.0, 0.0],
        };
        let cyl = s
            .body_create_solid_cylinder(0.6, 3.0, Some(&drill_axis))
            .unwrap();
        let drilled = s
            .body_boolean_general(block, cyl, BooleanOperation::Difference)
            .unwrap();
        assert_eq!(drilled.len(), 1);
        assert!(s.body_check(drilled[0]).unwrap().is_empty());
        let mp = s.body_ask_mass_properties(drilled[0]).unwrap();
        let exp_vol = 32.0 - PI * 0.6 * 0.6 * 2.0;
        assert!((mp.volume - exp_vol).abs() <= p.linear() * 5000.0);

        let tol = Tolerance::new(0.05, &p).unwrap();
        let mesh = s.body_tessellate(drilled[0], tol).unwrap();
        assert!(!mesh.triangles.is_empty());
        assert!(mesh.deviation_bound() <= 0.05 + p.linear() * 16.0);

        // 2. Fillet & chamfer on cylinder caps + block edges, plus transactional rollback on oversize radius:
        let cyl_edges = s.body_ask_edges(cyl).unwrap();
        let snapshot = s.clone();
        assert!(s.body_fillet_edges(cyl, &cyl_edges, 2.5).is_err());
        assert_eq!(s.entities, snapshot.entities);
        assert_eq!(s.tags, snapshot.tags);
        assert_eq!(s.model.bodies().count(), snapshot.model.bodies().count());

        let rounded_cyl = s.body_fillet_edges(cyl, &cyl_edges, 0.15).unwrap();
        assert!(s.body_check(rounded_cyl).unwrap().is_empty());
        let chamfered_cyl = s.body_chamfer_edges(cyl, &[cyl_edges[0]], 0.15).unwrap();
        assert!(s.body_check(chamfered_cyl).unwrap().is_empty());

        // 3. Sphere, torus, cone, hollowing, shelling, and sheet extraction/offset:
        let sph = s.body_create_solid_sphere(1.5, None).unwrap();
        let hollow_sph = s.body_hollow_solid(sph, 0.3).unwrap();
        assert!(s.body_check(hollow_sph).unwrap().is_empty());
        let v_hsph = s.body_ask_mass_properties(hollow_sph).unwrap().volume;
        let exp_hsph = (4.0 / 3.0) * PI * (1.5_f64.powi(3) - 1.2_f64.powi(3));
        assert!((v_hsph - exp_hsph).abs() <= 0.002);

        let sph_face = s.body_ask_faces(sph).unwrap()[0];
        let sph_sheet = s.body_extract_face_sheet(sph, sph_face).unwrap();
        let sph_sheet_off = s.body_offset_sheet_general(sph_sheet, 0.25).unwrap();
        assert!(s.body_check(sph_sheet_off).unwrap().is_empty());

        let blk_faces = s.body_ask_faces(block).unwrap();
        let shelled_blk = s.body_shell_solid(block, &[blk_faces[0]], 0.25).unwrap();
        assert!(s.body_check(shelled_blk).unwrap().is_empty());
    }
}
