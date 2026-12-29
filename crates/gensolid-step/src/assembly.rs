//! Product definitions, shape representations and rigid representation mappings.
//! The ISO 10303-43 placement convention is target · inverse(source). A transfer
//! starts from representations used by no other component, once per occurrence.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use gensolid_core::{Error, ErrorCode, Precision, Result};
use gensolid_math::{Frame, Point3, Vec3};

use crate::parse::{Instance, Value, ref_of};
use crate::{cartesian, direction, instance};

type Entities = HashMap<u32, Instance>;

/// File-local product identity and links to its geometry.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StepProduct {
    /// PRODUCT entity number.
    pub id: u32,
    /// Author's product identifier.
    pub identifier: String,
    /// Product name.
    pub name: String,
    /// PRODUCT_DEFINITION entities, possibly spanning several revisions.
    pub definitions: Vec<u32>,
    /// Representations reached through SHAPE_DEFINITION_REPRESENTATION.
    pub representations: Vec<u32>,
}

/// One reusable shape representation in the input graph.
#[derive(Clone, Debug, PartialEq)]
pub struct StepRepresentation {
    /// STEP entity number.
    pub id: u32,
    /// Context of items, when supplied.
    pub context: Option<u32>,
    /// Directly listed items, including placements and mappings.
    pub items: Vec<u32>,
    /// Owning product definitions, when present.
    pub definitions: Vec<u32>,
}

/// Component placement prior to expansion into world coordinates.
#[derive(Clone, Debug, PartialEq)]
pub struct StepComponent {
    /// Usage, mapped item or transformation relationship entity number.
    pub source: u32,
    /// Other source IDs that identify this particular use of the part.
    pub associations: Vec<u32>,
    /// Canonical parent shape representation.
    pub parent: u32,
    /// Canonical component shape representation.
    pub child: u32,
    /// Rigid mapping from component space to parent space.
    pub transform: Frame,
}

/// A particular use of a model item, including the full placement to the root.
#[derive(Clone, Debug, PartialEq)]
pub struct StepOccurrence {
    /// Root representation, or item itself for unrepresented shape data.
    pub root: u32,
    /// Ordered component usage, relationship or mapped item IDs.
    pub path: Vec<u32>,
    /// Unambiguous leaf PRODUCT ID, if available.
    pub product: Option<u32>,
    /// Direct owner representation when the file supplies one.
    pub representation: Option<u32>,
    /// Entity holding the actual geometry or topology.
    pub item: u32,
    /// Transforms points with `Frame::to_world` and directions with `Frame::vector_to_world`.
    pub transform: Frame,
    /// Enclosing representations, definitions and products in the input graph.
    pub ancestors: Vec<u32>,
}

impl StepOccurrence {
    /// Whether this use belongs to a selected item, assembly or product subtree.
    pub fn matches(&self, id: u32) -> bool {
        self.root == id
            || self.item == id
            || self.path.contains(&id)
            || self.ancestors.contains(&id)
    }
}

/// Product and occurrence indices. Keys always refer to source STEP entity IDs.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StepAssembly {
    /// Top-level representation IDs and standalone shape IDs, in source ID order.
    pub roots: Vec<u32>,
    /// Products before expanding instances.
    pub products: BTreeMap<u32, StepProduct>,
    /// Shape representations indexed by ID.
    pub representations: BTreeMap<u32, StepRepresentation>,
    /// Local component placements.
    pub components: Vec<StepComponent>,
    /// Expanded model items in deterministic root and occurrence order.
    pub occurrences: Vec<StepOccurrence>,
}

fn text(v: Option<&Value>) -> String {
    match v {
        Some(Value::Str(s)) => s.clone(),
        _ => String::new(),
    }
}

fn reference(args: &[Value], n: usize) -> Result<u32> {
    ref_of(
        args.get(n)
            .ok_or_else(|| Error::parse("missing STEP assembly attribute"))?,
    )
}

fn fields<'a>(e: &'a Instance, kind: &str) -> Option<&'a [Value]> {
    if e.type_name == kind {
        Some(&e.args)
    } else {
        e.components.get(kind).map(Vec::as_slice)
    }
}

fn usage(e: &Instance) -> bool {
    ["ASSEMBLY_COMPONENT_USAGE", "NEXT_ASSEMBLY_USAGE_OCCURRENCE"]
        .iter()
        .any(|name| fields(e, name).is_some())
}

fn is_shape_rep(name: &str) -> bool {
    name == "SHAPE_REPRESENTATION"
        || (name.ends_with("_SHAPE_REPRESENTATION")
            && name != "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
}

fn shape_items(e: &Instance) -> Option<&[Value]> {
    if is_shape_rep(&e.type_name) {
        Some(&e.args)
    } else if e.components.keys().any(|name| is_shape_rep(name)) {
        fields(e, "REPRESENTATION")
    } else {
        None
    }
}

/// Source attributes for a rigid mapping. Both placements may be displaced
/// and rotated. Composing translation alone would rotate around the wrong pivot.
fn between(source: Frame, target: Frame, p: &Precision) -> Result<Frame> {
    let rotate = |v: Vec3| {
        target.vector_to_world(Vec3::new(
            v.dot(source.x()),
            v.dot(source.y()),
            v.dot(source.z()),
        ))
    };
    Frame::new(
        target.to_world(source.to_local(Point3::ORIGIN)),
        rotate(Vec3::Z),
        rotate(Vec3::X),
        p,
    )
}

fn compose(parent: Frame, child: Frame, p: &Precision) -> Result<Frame> {
    Frame::new(
        parent.to_world(child.origin().to_vec()),
        parent.vector_to_world(child.z()),
        parent.vector_to_world(child.x()),
        p,
    )
}

fn axes(src: &Entities, id: u32, p: &Precision) -> Result<Frame> {
    let e = instance(src, id)?;
    let (x, y, origin, scale, z) = if let Some(a) = fields(e, "AXIS2_PLACEMENT_3D") {
        match a {
            [Value::Str(_), origin, z, x] => (x, &Value::Unset, origin, &Value::Unset, z),
            _ => return Err(Error::parse(format!("invalid STEP placement #{id}"))),
        }
    } else if let Some(a) = fields(e, "CARTESIAN_TRANSFORMATION_OPERATOR_3D") {
        match (a, fields(e, "CARTESIAN_TRANSFORMATION_OPERATOR")) {
            ([z], Some([x, y, origin, scale])) => (x, y, origin, scale, z),
            (
                [Value::Str(_), Value::Str(_), _, x, y, origin, scale, z]
                | [Value::Str(_), x, y, origin, scale, z],
                _,
            ) => (x, y, origin, scale, z),
            _ => {
                return Err(Error::parse(format!(
                    "invalid STEP Cartesian transformation #{id}"
                )));
            }
        }
    } else {
        return Err(Error::unimplemented(format!(
            "STEP #{id} is not a supported 3D placement"
        )));
    };
    match scale {
        Value::Unset | Value::Num(1.0) => {}
        Value::Num(_) => {
            return Err(Error::unimplemented(format!(
                "non-rigid scale in STEP #{id}"
            )));
        }
        _ => return Err(Error::parse(format!("invalid scale in STEP #{id}"))),
    }
    let axis = |v: &Value, default| {
        if matches!(v, Value::Unset) {
            Ok(default)
        } else {
            direction(src, ref_of(v)?)
        }
    };
    let z = axis(z, Vec3::Z)?;
    // ISO 10303-42 first_proj_axis has a prescribed fallback for omitted axis1.
    let default_x = if z.cross(Vec3::X).length() <= p.angular() * z.length() {
        Vec3::Y
    } else {
        Vec3::X
    };
    let result = Frame::new(cartesian(src, ref_of(origin)?)?, z, axis(x, default_x)?, p)?;
    if let Value::Ref(y_id) = y {
        let specified = direction(src, *y_id)?;
        if specified.dot(result.y()) <= p.angular() * specified.length() {
            return Err(Error::unimplemented(format!(
                "mirrored or singular frame in STEP #{id}"
            )));
        }
    } else if !matches!(y, Value::Unset) {
        return Err(Error::parse(format!("invalid second axis in STEP #{id}")));
    }
    Ok(result)
}

fn transformation(src: &Entities, id: u32, reverse: bool, p: &Precision) -> Result<Frame> {
    let e = instance(src, id)?;
    let (a, b) = if let Some(args) = fields(e, "ITEM_DEFINED_TRANSFORMATION") {
        (
            axes(src, reference(args, 2)?, p)?,
            axes(src, reference(args, 3)?, p)?,
        )
    } else {
        (Frame::WORLD, axes(src, id, p)?)
    };
    if reverse {
        between(b, a, p)
    } else {
        between(a, b, p)
    }
}

// Group alternate shape representations connected by untransformed shape
// relationships. A placement-only representation can carry the product links
// while its advanced B-rep is held by a different representation.
#[derive(Default)]
struct Group {
    items: BTreeMap<u32, u32>,
    sources: BTreeSet<u32>,
    definitions: BTreeSet<u32>,
    products: BTreeSet<u32>,
}

#[derive(Default)]
struct Links {
    definition_products: HashMap<u32, u32>,
    definition_shapes: BTreeMap<u32, Vec<u32>>,
    relationship_usage: HashMap<u32, u32>,
    usage_defs: BTreeMap<u32, (u32, u32)>,
    mapped_uses: HashMap<u32, (u32, u32)>,
    aliases: BTreeMap<u32, Vec<u32>>,
    mappings: Vec<(u32, u32, u32, Option<u32>)>,
}

fn product_definition(src: &Entities, shape: u32) -> Result<u32> {
    let part = instance(src, shape)?;
    if let Some(args) = fields(part, "PRODUCT_DEFINITION_SHAPE") {
        reference(args, 2)
    } else {
        Ok(shape)
    }
}

fn collect(src: &Entities, ids: &[u32], out: &mut StepAssembly) -> Result<Links> {
    let mut links = Links::default();
    for &id in ids {
        let e = instance(src, id)?;
        if let Some(a) = fields(e, "PRODUCT") {
            out.products.insert(
                id,
                StepProduct {
                    id,
                    identifier: text(a.first()),
                    name: text(a.get(1)),
                    ..Default::default()
                },
            );
        }
        if let Some(a) = fields(e, "PRODUCT_DEFINITION")
            .or_else(|| fields(e, "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS"))
        {
            let revision = instance(src, reference(a, 2)?)?;
            let formation =
                fields(revision, "PRODUCT_DEFINITION_FORMATION").unwrap_or(&revision.args);
            links
                .definition_products
                .insert(id, reference(formation, 2)?);
        }
        if let Some(a) = fields(e, "SHAPE_DEFINITION_REPRESENTATION") {
            let definition = product_definition(src, reference(a, 0)?)?;
            links
                .definition_shapes
                .entry(definition)
                .or_default()
                .push(reference(a, 1)?);
        }
        if let Some(a) = shape_items(e) {
            let items = match a.get(1) {
                Some(Value::List(items)) => items.iter().map(ref_of).collect::<Result<Vec<_>>>()?,
                _ => return Err(Error::parse(format!("missing STEP shape items in #{id}"))),
            };
            let context = match a.get(2) {
                Some(Value::Ref(c)) => Some(*c),
                Some(Value::Unset) => None,
                _ => return Err(Error::parse(format!("invalid STEP context in #{id}"))),
            };
            out.representations.insert(
                id,
                StepRepresentation {
                    id,
                    context,
                    items,
                    definitions: Vec::new(),
                },
            );
        }
        if usage(e) {
            let a = fields(e, "PRODUCT_DEFINITION_RELATIONSHIP").unwrap_or(&e.args);
            links
                .usage_defs
                .insert(id, (reference(a, 3)?, reference(a, 4)?));
        }
        if let Some(a) = fields(e, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
            let relation = reference(a, 0)?;
            let u = product_definition(src, reference(a, 1)?)?;
            if usage(instance(src, u)?) && links.relationship_usage.insert(relation, u).is_some() {
                return Err(Error::unimplemented(format!(
                    "multiple usages for STEP relationship #{relation}"
                )));
            }
        }
    }

    for (&id, &product) in &links.definition_products {
        if let Some(part) = out.products.get_mut(&product) {
            part.definitions.push(id);
        }
    }
    for (&def, shapes) in &links.definition_shapes {
        for &rep in shapes {
            if let Some(node) = out.representations.get_mut(&rep) {
                node.definitions.push(def);
                if let Some(part) = links
                    .definition_products
                    .get(&def)
                    .and_then(|id| out.products.get_mut(id))
                {
                    part.representations.push(rep);
                }
            }
        }
    }
    for product in out.products.values_mut() {
        product.definitions.sort_unstable();
        product.representations.sort_unstable();
        product.representations.dedup();
    }
    // ISO 10303 item definition structure F.2.2: a second shape containing
    // just the mapped item identifies which product usage the placement is
    // for. Its geometry is already present in the assembly representation.
    for &usage in links.usage_defs.keys() {
        if let Some(reps) = links.definition_shapes.get(&usage) {
            for &helper in reps {
                if let Some(rep) = out.representations.get(&helper)
                    && let [item] = rep.items.as_slice()
                    && fields(instance(src, *item)?, "MAPPED_ITEM").is_some()
                    && links.mapped_uses.insert(*item, (usage, helper)).is_some()
                {
                    return Err(Error::unimplemented(format!(
                        "ambiguous STEP mapped item #{item}"
                    )));
                }
            }
        }
    }
    for &id in ids {
        let e = instance(src, id)?;
        let trans = fields(e, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
            .or_else(|| fields(e, "SHAPE_REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"));
        let plain = fields(e, "SHAPE_REPRESENTATION_RELATIONSHIP")
            .or_else(|| fields(e, "REPRESENTATION_RELATIONSHIP"));
        let Some(a) = fields(e, "REPRESENTATION_RELATIONSHIP").or(plain).or(trans) else {
            continue;
        };
        let r1 = reference(a, 2)?;
        let r2 = reference(a, 3)?;
        if !out.representations.contains_key(&r1) || !out.representations.contains_key(&r2) {
            if links.relationship_usage.contains_key(&id) {
                return Err(Error::unimplemented(format!(
                    "non-shape representation in STEP usage #{id}"
                )));
            }
            continue;
        }
        if trans.is_some() || links.relationship_usage.contains_key(&id) {
            let operator = trans
                .map(|args| reference(args, if args.len() == 1 { 0 } else { 4 }))
                .transpose()?;
            links.mappings.push((id, r1, r2, operator));
        } else {
            links.aliases.entry(r1).or_default().push(r2);
            links.aliases.entry(r2).or_default().push(r1);
        }
    }
    Ok(links)
}

fn ignored_item(kind: &str) -> bool {
    matches!(
        kind,
        "AXIS1_PLACEMENT"
            | "AXIS2_PLACEMENT_3D"
            | "AXIS2_PLACEMENT_2D"
            | "CARTESIAN_TRANSFORMATION_OPERATOR_3D"
            | "DIRECTION"
    )
}

type RepresentationGroups = (BTreeMap<u32, Group>, HashMap<u32, u32>);

fn groups(
    src: &Entities,
    reps: &BTreeMap<u32, StepRepresentation>,
    links: &Links,
) -> Result<RepresentationGroups> {
    let mut owners = HashMap::new();
    let mut all = BTreeMap::new();
    for &root in reps.keys() {
        if owners.contains_key(&root) {
            continue;
        }
        let mut stack = vec![root];
        let mut group = Group::default();
        while let Some(rep) = stack.pop() {
            if owners.insert(rep, root).is_some() {
                continue;
            }
            let node = reps
                .get(&rep)
                .ok_or_else(|| Error::parse("missing STEP representation"))?;
            group.sources.insert(rep);
            for &def in &node.definitions {
                group.definitions.insert(def);
                if let Some(&product) = links.definition_products.get(&def) {
                    group.products.insert(product);
                }
            }
            for &item in &node.items {
                if !ignored_item(&instance(src, item)?.type_name) {
                    group.items.entry(item).or_insert(rep);
                }
            }
            if let Some(aliases) = links.aliases.get(&rep) {
                stack.extend(aliases);
            }
        }
        all.insert(root, group);
    }
    Ok((all, owners))
}

fn component_edges(
    src: &Entities,
    p: &Precision,
    links: &Links,
    owners: &HashMap<u32, u32>,
    graph: &mut BTreeMap<u32, Group>,
) -> Result<Vec<StepComponent>> {
    let owner = |rep: u32| {
        owners.get(&rep).copied().ok_or_else(|| {
            Error::unimplemented(format!("STEP representation #{rep} cannot be mapped"))
        })
    };
    let mut result = Vec::new();
    let mut linked = HashSet::new();
    for &(relation, r1, r2, operator) in &links.mappings {
        let first = owner(r1)?;
        let second = owner(r2)?;
        let source = links
            .relationship_usage
            .get(&relation)
            .copied()
            .unwrap_or(relation);
        let mut reverse = false;
        if let Some(&(parent, child)) = links.usage_defs.get(&source) {
            linked.insert(source);
            let left = &graph
                .get(&first)
                .ok_or_else(|| Error::internal("missing first STEP group"))?
                .definitions;
            let right = &graph
                .get(&second)
                .ok_or_else(|| Error::internal("missing second STEP group"))?
                .definitions;
            let direct = left.contains(&child) || right.contains(&parent);
            reverse = left.contains(&parent) || right.contains(&child);
            if direct && reverse {
                return Err(Error::parse(format!(
                    "conflicting STEP placement direction for usage #{source}"
                )));
            }
        }
        let (parent, child) = if reverse {
            (first, second)
        } else {
            (second, first)
        };
        let transform = match operator {
            Some(op) => transformation(src, op, reverse, p)?,
            None => Frame::WORLD,
        };
        result.push(StepComponent {
            source,
            associations: if source == relation {
                Vec::new()
            } else {
                vec![relation]
            },
            parent,
            child,
            transform,
        });
    }
    for (&parent, group) in graph.iter_mut() {
        let mut mapped = Vec::new();
        for &id in group.items.keys() {
            let e = instance(src, id)?;
            let Some(a) = fields(e, "MAPPED_ITEM") else {
                continue;
            };
            let (source_id, associations) =
                if let Some(&(usage, helper)) = links.mapped_uses.get(&id) {
                    if group.sources.len() == 1
                        && group.definitions.len() == 1
                        && group.sources.contains(&helper)
                    {
                        mapped.push(id);
                        continue;
                    }
                    linked.insert(usage);
                    (usage, vec![id, helper])
                } else {
                    (id, Vec::new())
                };
            let [map, target] = a.get(a.len().saturating_sub(2)..).unwrap_or_default() else {
                return Err(Error::parse(format!("invalid STEP mapped item #{id}")));
            };
            let map_id = ref_of(map)?;
            let args = fields(instance(src, map_id)?, "REPRESENTATION_MAP").ok_or_else(|| {
                Error::parse(format!("invalid STEP representation map #{map_id}"))
            })?;
            let source = axes(src, reference(args, 0)?, p)?;
            let child = owner(reference(args, 1)?)?;
            let target = axes(src, ref_of(target)?, p)?;
            result.push(StepComponent {
                source: source_id,
                associations,
                parent,
                child,
                transform: between(source, target, p)?,
            });
            mapped.push(id);
        }
        for id in mapped {
            group.items.remove(&id);
        }
    }
    // Direct product usage without an explicit transformation shares the local
    // frame. Avoid duplicating occurrences already positioned by mapped items.
    let unique = |definition: u32| -> Result<u32> {
        let shape_ids = links.definition_shapes.get(&definition).ok_or_else(|| {
            Error::unimplemented(format!(
                "no local STEP shape for component definition #{definition}"
            ))
        })?;
        let roots: BTreeSet<_> = shape_ids
            .iter()
            .map(|&rep| owner(rep))
            .collect::<Result<_>>()?;
        if roots.len() != 1 {
            return Err(Error::unimplemented(format!(
                "ambiguous STEP representations of definition #{definition}"
            )));
        }
        roots
            .first()
            .copied()
            .ok_or_else(|| Error::parse("missing STEP component shape"))
    };
    let mapped_pairs: HashSet<_> = result.iter().map(|e| (e.parent, e.child)).collect();
    let explicit_uses: HashSet<_> = links
        .mapped_uses
        .values()
        .map(|(usage, _)| *usage)
        .collect();
    for (&source, &(parent, child)) in &links.usage_defs {
        if linked.contains(&source) {
            continue;
        }
        if explicit_uses.contains(&source) {
            return Err(Error::parse(format!(
                "STEP usage #{source} mapped item missing from assembly"
            )));
        }
        let (parent, child) = (unique(parent)?, unique(child)?);
        if !mapped_pairs.contains(&(parent, child)) {
            result.push(StepComponent {
                source,
                associations: Vec::new(),
                parent,
                child,
                transform: Frame::WORLD,
            });
        }
    }
    result.sort_unstable_by_key(|c| (c.parent, c.source, c.child));
    Ok(result)
}

fn standalone(kind: &str) -> bool {
    matches!(
        kind,
        "MANIFOLD_SOLID_BREP"
            | "BREP_WITH_VOIDS"
            | "FACETED_BREP"
            | "FACETED_BREP_AND_BREP_WITH_VOIDS"
            | "SHELL_BASED_SURFACE_MODEL"
            | "FACE_BASED_SURFACE_MODEL"
            | "EDGE_BASED_WIREFRAME_MODEL"
            | "GEOMETRIC_CURVE_SET"
            | "GEOMETRIC_SET"
            | "TESSELLATED_SOLID"
            | "TESSELLATED_SHELL"
            | "SOLID_REPLICA"
            | "CSG_SOLID"
            | "BOOLEAN_RESULT"
            | "BOOLEAN_CLIPPING_RESULT"
            | "EXTRUDED_AREA_SOLID"
            | "REVOLVED_AREA_SOLID"
            | "SWEPT_DISK_SOLID"
            | "CLOSED_SHELL"
            | "OPEN_SHELL"
            | "CONNECTED_FACE_SET"
            | "CONNECTED_EDGE_SET"
            | "RECTANGULAR_TRIMMED_SURFACE"
    )
}

fn subshape_refs(args: &[Value], found: &mut HashSet<u32>) {
    for arg in args {
        match arg {
            Value::Ref(id) => {
                found.insert(*id);
            }
            Value::List(items) | Value::Typed(_, items) => subshape_refs(items, found),
            _ => (),
        }
    }
}

fn standalone_items(src: &Entities, ids: &[u32], graph: &BTreeMap<u32, Group>) -> Result<Vec<u32>> {
    let mut owned: HashSet<u32> = graph
        .values()
        .flat_map(|g| g.items.keys().copied())
        .collect();
    let mut candidates = Vec::new();
    for &id in ids {
        let e = instance(src, id)?;
        let top = standalone(&e.type_name) || e.components.keys().any(|n| standalone(n));
        if top {
            candidates.push(id);
        }
        if top
            || matches!(
                e.type_name.as_str(),
                "ORIENTED_CLOSED_SHELL" | "ORIENTED_OPEN_SHELL" | "ORIENTED_CONNECTED_EDGE_SET"
            )
        {
            subshape_refs(&e.args, &mut owned);
            for args in e.components.values() {
                subshape_refs(args, &mut owned);
            }
        }
    }
    candidates.retain(|id| !owned.contains(id));
    // Minimal Part 21 files can consist of just a single bounded curve or
    // face. Avoid promoting unused construction curves in a normal assembly.
    if candidates.is_empty() && graph.is_empty() {
        for e in src.values() {
            subshape_refs(&e.args, &mut owned);
            for args in e.components.values() {
                subshape_refs(args, &mut owned);
            }
        }
        for &id in ids {
            if !owned.contains(&id) && crate::shapes::selectable(instance(src, id)?) {
                candidates.push(id);
            }
        }
    }
    Ok(candidates)
}

const MAX_USES: usize = 1_000_000;

// A GEOMETRIC_SET can contain patches along with curves. They cannot share
// one wire body. Preserve the enclosing set as a selectable occurrence parent,
// retaining the same rigid transform and product information on each member.
fn split_patch_sets(src: &Entities, out: &mut StepAssembly) -> Result<()> {
    let mut sets = HashMap::new();
    for (&id, e) in src {
        if e.type_name != "GEOMETRIC_SET" {
            continue;
        }
        let [_, Value::List(items)] = e.args.as_slice() else {
            continue;
        };
        if items.len() < 2 {
            continue;
        }
        let members = items.iter().map(ref_of).collect::<Result<Vec<_>>>()?;
        if members.iter().any(|key| {
            src.get(key)
                .is_some_and(|item| item.type_name == "RECTANGULAR_TRIMMED_SURFACE")
        }) {
            if members.iter().collect::<HashSet<_>>().len() != members.len() {
                return Err(Error::parse("duplicate STEP geometric set member"));
            }
            sets.insert(id, members);
        }
    }
    if sets.is_empty() {
        return Ok(());
    }
    for mut occurrence in std::mem::take(&mut out.occurrences) {
        let members = sets.get(&occurrence.item);
        if out.occurrences.len() + members.map_or(1, Vec::len) > MAX_USES {
            return Err(Error::new(
                ErrorCode::CapacityExceeded,
                "STEP geometry set expansion limit exceeded",
            ));
        }
        if let Some(members) = members {
            occurrence.ancestors.push(occurrence.item);
            for &id in members {
                occurrence.item = id;
                out.occurrences.push(occurrence.clone());
            }
        } else {
            out.occurrences.push(occurrence);
        }
    }
    Ok(())
}

fn expand(out: &mut StepAssembly, graph: &BTreeMap<u32, Group>, p: &Precision) -> Result<()> {
    let mut roots: BTreeSet<_> = graph.keys().copied().collect();
    let mut edges = HashMap::<u32, Vec<&StepComponent>>::new();
    for edge in &out.components {
        roots.remove(&edge.child);
        edges.entry(edge.parent).or_default().push(edge);
    }
    let mut seen = HashSet::new();
    let mut count = 0;
    // Bound occurrence expansion independently of file size. Even an acyclic
    // nested assembly can have exponentially more paths than distinct nodes.
    const MAX_DEPTH: usize = 256;
    let capacity = || {
        Error::new(
            ErrorCode::CapacityExceeded,
            "STEP assembly expansion limit exceeded",
        )
    };
    for root in roots {
        let previous = out.occurrences.len();
        let mut stack = vec![(root, Frame::WORLD, Vec::<u32>::new(), Vec::<u32>::new())];
        while let Some((rep, transform, path, mut ancestors)) = stack.pop() {
            if ancestors.contains(&rep) {
                return Err(Error::parse(format!("cycle in STEP assembly at #{rep}")));
            }
            seen.insert(rep);
            let group = graph
                .get(&rep)
                .ok_or_else(|| Error::parse("STEP component representation missing"))?;
            ancestors.extend(&group.sources);
            ancestors.extend(&group.definitions);
            ancestors.extend(&group.products);
            let product = if group.products.len() == 1 {
                group.products.first().copied()
            } else {
                None
            };
            for (&item, &owner) in &group.items {
                if out.occurrences.len() >= MAX_USES {
                    return Err(capacity());
                }
                out.occurrences.push(StepOccurrence {
                    root,
                    path: path.clone(),
                    product,
                    representation: Some(owner),
                    item,
                    transform,
                    ancestors: ancestors.clone(),
                });
            }
            if let Some(children) = edges.get(&rep) {
                if count + children.len() > MAX_USES || path.len() >= MAX_DEPTH {
                    return Err(capacity());
                }
                count += children.len();
                for edge in children.iter().rev() {
                    let mut branch = path.clone();
                    branch.push(edge.source);
                    let mut inherited = ancestors.clone();
                    inherited.extend(&edge.associations);
                    stack.push((
                        edge.child,
                        compose(transform, edge.transform, p)?,
                        branch,
                        inherited,
                    ));
                }
            }
        }
        if previous != out.occurrences.len() {
            out.roots.push(root);
        }
    }
    if seen.len() != graph.len() {
        return Err(Error::parse(
            "cycle in STEP assembly with no root representation",
        ));
    }
    Ok(())
}

pub(crate) fn index(src: &Entities, precision: Precision) -> Result<StepAssembly> {
    let mut ids: Vec<_> = src.keys().copied().collect();
    ids.sort_unstable();
    let mut out = StepAssembly::default();
    let links = collect(src, &ids, &mut out)?;
    let (mut graph, owners) = groups(src, &out.representations, &links)?;
    out.components = component_edges(src, &precision, &links, &owners, &mut graph)?;
    expand(&mut out, &graph, &precision)?;
    for item in standalone_items(src, &ids, &graph)? {
        out.roots.push(item);
        out.occurrences.push(StepOccurrence {
            root: item,
            path: Vec::new(),
            product: None,
            representation: None,
            item,
            transform: Frame::WORLD,
            ancestors: Vec::new(),
        });
    }
    split_patch_sets(src, &mut out)?;
    out.roots.sort_unstable();
    out.occurrences.sort_by_key(|occ| occ.root);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse::{parse_data, parse_document};
    use proptest::prelude::*;

    fn graph(extra: &str) -> Result<StepAssembly> {
        let src = parse_data(&format!(
            "DATA;
            #1=REPRESENTATION_CONTEXT('','');
            #2=CARTESIAN_POINT('',(1.,0.,0.));
            #3=CARTESIAN_POINT('',(10.,20.,30.));
            #4=DIRECTION('',(0.,0.,1.));
            #5=DIRECTION('',(0.,1.,0.));
            #6=AXIS2_PLACEMENT_3D('',#2,$,$);
            #7=AXIS2_PLACEMENT_3D('',#3,#4,#5);
            #8=CARTESIAN_POINT('',(0.,0.,0.));
            #9=AXIS2_PLACEMENT_3D('',#8,$,$);
            #10=GEOMETRIC_SET('points',(#2));
            #11=SHAPE_REPRESENTATION('part',(#6,#10),#1);
            #12=REPRESENTATION_MAP(#6,#11);
            {extra}
            ENDSEC;"
        ))?;
        index(&src, Precision::DEFAULT)
    }

    #[test]
    fn repeated_mapping_rotates_about_the_source_origin() -> Result<()> {
        let a = graph(
            "
            #13=MAPPED_ITEM('first',#12,#7);
            #14=MAPPED_ITEM('second',#12,#9);
            #15=SHAPE_REPRESENTATION('assembly',(#13,#14),#1);
            #16=REPRESENTATION_MAP(#9,#15);
            #17=MAPPED_ITEM('nested',#16,#7);
            #18=SHAPE_REPRESENTATION('outer',(#17),#1);",
        )?;
        assert_eq!(a.roots, vec![18]);
        assert_eq!(a.occurrences.len(), 2);
        let first = &a.occurrences[0];
        let second = &a.occurrences[1];
        assert_eq!(first.path, vec![17, 13]);
        assert_eq!(second.path, vec![17, 14]);
        assert!(first.matches(11) && first.matches(15) && first.matches(18) && !first.matches(14));
        assert_eq!(first.item, 10);
        assert_eq!(second.item, 10);
        assert_eq!(
            first.transform.to_world(Vec3::X),
            Point3::new(-10.0, 30.0, 60.0)
        );
        assert_eq!(
            second.transform.to_world(Vec3::X),
            Point3::new(10.0, 20.0, 30.0)
        );
        Ok(())
    }

    #[test]
    fn product_uses_follow_relationship_direction_in_both_orders() -> Result<()> {
        let a = graph(
            "
            #13=SHAPE_REPRESENTATION('assembly',(#7,#9),#1);
            #14=PRODUCT('A','outer product','',());
            #15=PRODUCT_DEFINITION_FORMATION('','',#14);
            #16=PRODUCT_DEFINITION('','',#15,#1);
            #17=PRODUCT_DEFINITION_SHAPE('','',#16);
            #18=SHAPE_DEFINITION_REPRESENTATION(#17,#13);
            #19=PRODUCT('B','pin','',());
            #20=PRODUCT_DEFINITION_FORMATION('','',#19);
            #21=PRODUCT_DEFINITION('','',#20,#1);
            #22=PRODUCT_DEFINITION_SHAPE('','',#21);
            #23=SHAPE_DEFINITION_REPRESENTATION(#22,#24);
            #24=SHAPE_REPRESENTATION('link',(#6),#1);
            #25=SHAPE_REPRESENTATION_RELATIONSHIP('','',#24,#11);
            #30=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','pin 1','',#16,#21,$);
            #31=PRODUCT_DEFINITION_SHAPE('','',#30);
            #32=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#33,#31);
            #33=(REPRESENTATION_RELATIONSHIP('','',#24,#13)
                 REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#34)
                 SHAPE_REPRESENTATION_RELATIONSHIP());
            #34=ITEM_DEFINED_TRANSFORMATION('','',#6,#7);
            #40=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','pin 2','',#16,#21,$);
            #41=PRODUCT_DEFINITION_SHAPE('','',#40);
            #42=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#43,#41);
            #43=REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION('','',#13,#24,#44);
            #44=ITEM_DEFINED_TRANSFORMATION('','',#9,#6);",
        )?;
        assert_eq!(a.roots, vec![13]);
        assert_eq!(a.occurrences.len(), 2);
        assert_eq!(a.products[&19].representations, vec![24]);
        let first = &a.occurrences[0];
        assert!(first.matches(14) && first.matches(16) && first.matches(30) && first.matches(19));
        assert_eq!(first.product, Some(19));
        assert_eq!(
            first.transform.to_world(Vec3::X),
            Point3::new(10.0, 20.0, 30.0)
        );
        assert_eq!(a.occurrences[1].transform.to_world(Vec3::X), Point3::ORIGIN);
        Ok(())
    }

    #[test]
    fn detects_cycles_and_unsupported_cartesian_scaling() {
        assert!(
            graph(
                "#13=REPRESENTATION_MAP(#9,#15);#14=MAPPED_ITEM('',#13,#7);
            #15=SHAPE_REPRESENTATION('cycle',(#14),#1);"
            )
            .is_err()
        );
        assert!(
            matches!(graph("#13=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',$,$,#3,2.,$);
            #14=MAPPED_ITEM('',#12,#13); #15=SHAPE_REPRESENTATION('',(#14),#1);"),
            Err(e) if e.code()==ErrorCode::Unimplemented)
        );
    }

    #[test]
    fn assembly_index_preserves_unrepresented_solids_once() -> Result<()> {
        let mut src = parse_document(include_str!("../tests/fixtures/block.step"))?;
        let block = instance(&src, 15)?.clone();
        src.insert(999, block);
        let out = index(&src, Precision::DEFAULT)?;
        assert_eq!(out.roots, vec![10, 999]);
        assert_eq!(out.occurrences.len(), 2);
        assert_eq!(out.occurrences[0].product, Some(7));
        assert_eq!(out.occurrences[1].item, 999);
        Ok(())
    }

    proptest! {
        #[test]
        fn rigid_frames_preserve_local_coordinates(
            a in -3.0f64..3.0, b in -3.0f64..3.0, x in -100.0f64..100.0,
            y in -100.0f64..100.0, z in -100.0f64..100.0) {
            let p=Precision::DEFAULT;
            let src=Frame::new(Point3::new(x,y,z),Vec3::X,Vec3::new(0.0,a.sin(),a.cos()),&p)?;
            let dst=Frame::new(Point3::new(z,x,y),Vec3::Y,Vec3::new(b.sin(),0.0,b.cos()),&p)?;
            let to_world=between(src,dst,&p)?;
            let v=Vec3::new(y,z,x);
            prop_assert!(to_world.to_world(src.to_world(v).to_vec()).distance(dst.to_world(v))<=p.linear());
        }
    }
}
