//! Length, plane-angle and uncertainty contexts. All normalization happens
//! before geometry construction. UV coordinates stay in parameter space.
use super::*;
use std::collections::BTreeMap;

/// Length unit in which the model and user-provided Precision are expressed.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum LengthUnit {
    /// Preserve a common file unit, normalize mixed-unit documents to mm.
    #[default]
    Automatic,
    /// Use file coordinates. Mixed length units require a specific target.
    Source,
    /// Metres.
    Metre,
    /// Millimetres.
    Millimetre,
    /// Inches.
    Inch,
}
impl LengthUnit {
    fn metres(self) -> Option<f64> {
        match self {
            Self::Automatic | Self::Source => None,
            Self::Metre => Some(1.0),
            Self::Millimetre => Some(1.0 / 1000.0),
            Self::Inch => Some(0.0254),
        }
    }
}

/// Scales applied to a 3D representation. Missing unit declarations mean
/// coordinates already use the requested model unit and angles are radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepUnits {
    /// Physical length of one source coordinate unit, in metres if declared.
    pub source_metres: Option<f64>,
    /// Model units per source length.
    pub length: f64,
    /// Radians per source angle.
    pub angle: f64,
    /// Declared length uncertainty, in model units.
    pub uncertainty: Option<f64>,
}
impl Default for StepUnits {
    fn default() -> Self {
        Self {
            source_metres: None,
            length: 1.0,
            angle: 1.0,
            uncertainty: None,
        }
    }
}

fn positive(x: f64) -> Result<f64> {
    if x.is_finite() && x > 0.0 {
        Ok(x)
    } else {
        Err(Error::parse("invalid STEP unit factor"))
    }
}

fn prefix(v: &Value) -> Result<f64> {
    let Value::Enum(name) = v else {
        return if matches!(v, Value::Unset) {
            Ok(1.0)
        } else {
            Err(Error::parse("invalid SI prefix"))
        };
    };
    let power = match name.as_str() {
        "EXA" => 18,
        "PETA" => 15,
        "TERA" => 12,
        "GIGA" => 9,
        "MEGA" => 6,
        "KILO" => 3,
        "HECTO" => 2,
        "DECA" => 1,
        "DECI" => -1,
        "CENTI" => -2,
        "MILLI" => -3,
        "MICRO" => -6,
        "NANO" => -9,
        "PICO" => -12,
        "FEMTO" => -15,
        "ATTO" => -18,
        _ => return Err(Error::unsupported(format!("unknown SI prefix {name}"))),
    };
    Ok(10f64.powi(power))
}

fn component<'a>(e: &'a Instance, kind: &str) -> Option<&'a [Value]> {
    if e.type_name == kind {
        Some(&e.args)
    } else {
        e.components.get(kind).map(Vec::as_slice)
    }
}

fn measure(args: &[Value]) -> Result<(f64, u32)> {
    let [value, Value::Ref(unit), ..] = args else {
        return Err(Error::parse("invalid STEP measure with unit"));
    };
    let value = match value {
        Value::Typed(_, a) => a.first(),
        _ => Some(value),
    };
    let Some(Value::Num(n)) = value else {
        return Err(Error::parse("non-numeric STEP measure"));
    };
    Ok((*n, *unit))
}

// Follow conversion factors iteratively so cyclic unit definitions fail cleanly.
fn factor(data: &HashMap<u32, Instance>, mut id: u32, length: bool) -> Result<f64> {
    let mut seen = HashSet::new();
    let mut value = 1.0;
    while seen.insert(id) {
        let e = instance(data, id)?;
        if let Some([pre, Value::Enum(unit)]) = component(e, "SI_UNIT") {
            if unit != if length { "METRE" } else { "RADIAN" } {
                return Err(Error::parse("inconsistent STEP unit dimensions"));
            }
            return positive(value * prefix(pre)?);
        }
        let Some([_, Value::Ref(r)]) = component(e, "CONVERSION_BASED_UNIT") else {
            return Err(Error::unimplemented(format!(
                "STEP unit #{id} cannot be resolved"
            )));
        };
        let m = instance(data, *r)?;
        let (v, next) = measure(component(m, "MEASURE_WITH_UNIT").unwrap_or(&m.args))?;
        value = positive(v * value)?;
        id = next;
    }
    Err(Error::parse("cyclic STEP conversion factors"))
}

fn context(
    data: &HashMap<u32, Instance>,
    e: &Instance,
    target: LengthUnit,
) -> Result<(StepUnits, Option<f64>)> {
    let mut units = StepUnits::default();
    let mut length = None;
    let mut angle = None;
    if let Some(values) = component(e, "GLOBAL_UNIT_ASSIGNED_CONTEXT") {
        let list = values
            .last()
            .ok_or_else(|| Error::parse("empty unit context"))?;
        for id in refs(list)? {
            let unit = instance(data, id)?;
            if component(unit, "LENGTH_UNIT").is_some()
                && length.replace(factor(data, id, true)?).is_some()
            {
                return Err(Error::parse("duplicate STEP length unit"));
            }
            if component(unit, "PLANE_ANGLE_UNIT").is_some()
                && angle.replace(factor(data, id, false)?).is_some()
            {
                return Err(Error::parse("duplicate STEP angle unit"));
            }
        }
    }
    units.source_metres = length;
    if let Some(l) = length {
        units.length = positive(l / target.metres().unwrap_or(l))?;
    }
    units.angle = angle.unwrap_or(1.0);
    if let Some(values) = component(e, "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") {
        let list = values
            .last()
            .ok_or_else(|| Error::parse("empty uncertainty context"))?;
        for id in refs(list)? {
            let record = instance(data, id)?;
            let (v, u) = measure(component(record, "MEASURE_WITH_UNIT").unwrap_or(&record.args))?;
            if component(instance(data, u)?, "LENGTH_UNIT").is_some() {
                let base = target
                    .metres()
                    .or(length)
                    .ok_or_else(|| Error::parse("missing length unit"))?;
                let distance = v * factor(data, u, true)? / base;
                if !distance.is_finite() || distance < 0.0 {
                    return Err(Error::parse("invalid STEP uncertainty"));
                }
                units.uncertainty = Some(distance.max(units.uncertainty.unwrap_or_default()));
            }
        }
    }
    Ok((units, length))
}

fn collect(values: &[Value], stack: &mut Vec<u32>) {
    for v in values {
        match v {
            Value::Ref(id) => stack.push(*id),
            Value::List(a) | Value::Typed(_, a) => collect(a, stack),
            _ => (),
        }
    }
}
fn scale_num(value: &mut Value, f: f64) -> Result<()> {
    let Value::Num(n) = value else {
        return Err(Error::parse("expected STEP dimension"));
    };
    *n *= f;
    if !n.is_finite() {
        return Err(Error::parse("STEP dimension overflow"));
    }
    Ok(())
}
fn scale(e: &mut Instance, units: StepUnits, is_2d: bool) -> Result<()> {
    let l = units.length;
    let a = &mut e.args;
    match e.type_name.as_str() {
        "CARTESIAN_POINT" => {
            if let Some(Value::List(coords)) = a.get_mut(1)
                && coords.len() == 3
            {
                for v in coords {
                    scale_num(v, l)?;
                }
            }
        }
        "VECTOR"
        | "CIRCLE"
        | "PARABOLA"
        | "CYLINDRICAL_SURFACE"
        | "SPHERICAL_SURFACE"
        | "OFFSET_CURVE_3D"
        | "OFFSET_SURFACE"
            if !is_2d =>
        {
            if let Some(v) = a.get_mut(2) {
                scale_num(v, l)?;
            }
        }
        "ELLIPSE" | "HYPERBOLA" | "TOROIDAL_SURFACE" | "CONICAL_SURFACE" if !is_2d => {
            if let [_, _, r, b] = a.as_mut_slice() {
                scale_num(r, l)?;
                scale_num(
                    b,
                    if e.type_name == "CONICAL_SURFACE" {
                        units.angle
                    } else {
                        l
                    },
                )?;
            }
        }
        _ => (),
    }
    Ok(())
}

pub(crate) struct UnitIndex {
    pub contexts: BTreeMap<u32, StepUnits>,
    pub by_entity: HashMap<u32, StepUnits>,
}

pub(crate) fn normalize(
    data: &mut HashMap<u32, Instance>,
    target: LengthUnit,
) -> Result<UnitIndex> {
    let mut contexts = BTreeMap::new();
    let mut source = None;
    for (&id, e) in data.iter() {
        if let Some([Value::Num(dim)]) = component(e, "GEOMETRIC_REPRESENTATION_CONTEXT")
            && *dim > 2.0
        {
            let (u, size) = context(data, e, target)?;
            if target.metres().is_none()
                && let Some(size) = size
                && source
                    .replace(size)
                    .is_some_and(|x: f64| x.to_bits() != size.to_bits())
            {
                if target == LengthUnit::Automatic {
                    return normalize(data, LengthUnit::Millimetre);
                }
                return Err(Error::unsupported(
                    "mixed STEP length units need a target unit",
                ));
            }
            contexts.insert(id, u);
        }
    }
    let mut by_entity = HashMap::new();
    let mut seen = HashSet::new();
    // Origins of representation maps live in the mapped component's frame,
    // even when only the map (not the representation's items) references one.
    let mut extra: HashMap<u32, Vec<u32>> = HashMap::new();
    for e in data.values() {
        if e.type_name == "REPRESENTATION_MAP"
            && let [Value::Ref(origin), Value::Ref(rep)] = e.args.as_slice()
        {
            extra.entry(*rep).or_default().push(*origin);
        }
        let rel = component(e, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
            .or_else(|| component(e, "SHAPE_REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"));
        if let Some(rel) = rel
            && let Some(Value::Ref(op)) = rel.last()
            && let Some([_, _, Value::Ref(a), Value::Ref(b)]) =
                component(instance(data, *op)?, "ITEM_DEFINED_TRANSFORMATION")
            && let [_, _, Value::Ref(from), Value::Ref(to), ..] =
                component(e, "REPRESENTATION_RELATIONSHIP").unwrap_or(rel)
        {
            extra.entry(*from).or_default().push(*a);
            extra.entry(*to).or_default().push(*b);
        }
    }
    for (&id, e) in data.iter() {
        let rep = component(e, "REPRESENTATION").unwrap_or(&e.args);
        let [_, Value::List(items), Value::Ref(ctx)] = rep else {
            continue;
        };
        let Some(&u) = contexts.get(ctx) else {
            continue;
        };
        by_entity.insert(id, u);
        let mut stack = extra.remove(&id).unwrap_or_default();
        collect(items, &mut stack);
        while let Some(k) = stack.pop() {
            if !seen.insert((k, *ctx)) {
                continue;
            }
            let current = instance(data, k)?;
            // A mapped representation carries its own context.
            if current.type_name.ends_with("REPRESENTATION")
                || matches!(
                    current.type_name.as_str(),
                    "PCURVE" | "REPRESENTATION_MAP" | "DIRECTION"
                )
            {
                continue;
            }
            if let Some(prev) = by_entity.insert(k, u)
                && prev != u
            {
                return Err(Error::unsupported(format!(
                    "STEP #{k} shared by incompatible unit contexts"
                )));
            }
            collect(&current.args, &mut stack);
            for a in current.components.values() {
                collect(a, &mut stack);
            }
        }
    }
    let fallback = if contexts.len() == 1 {
        contexts.values().next().copied().unwrap_or_default()
    } else {
        StepUnits::default()
    };
    let flat: HashSet<_> = data
        .iter()
        .filter_map(|(&id, e)| {
            (e.type_name == "AXIS2_PLACEMENT_2D"
                || (e.type_name == "DIRECTION"
                    && matches!(e.args.get(1),Some(Value::List(c)) if c.len()==2)))
            .then_some(id)
        })
        .collect();
    // Resolve dimensions of parameter bounds from their basis geometry.
    // A line parameter multiplies the vector magnitude (already scaled).
    let bases: HashMap<u32, String> = data
        .iter()
        .filter_map(|(&id, e)| {
            if matches!(
                e.type_name.as_str(),
                "RECTANGULAR_TRIMMED_SURFACE" | "TRIMMED_CURVE"
            ) && let Some(Value::Ref(r)) = e.args.get(1)
            {
                return data.get(r).map(|base| (id, base.type_name.clone()));
            }
            None
        })
        .collect();
    for (&id, e) in data.iter_mut() {
        let is_2d = matches!(e.args.get(1),Some(Value::Ref(r)) if flat.contains(r));
        let u = *by_entity.entry(id).or_insert(fallback);
        if let Some(basis) = bases.get(&id) {
            if e.type_name == "RECTANGULAR_TRIMMED_SURFACE" {
                let (x, y) = match basis.as_str() {
                    "PLANE" => (u.length, u.length),
                    "CYLINDRICAL_SURFACE" | "CONICAL_SURFACE" => (u.angle, u.length),
                    "SPHERICAL_SURFACE" | "TOROIDAL_SURFACE" => (u.angle, u.angle),
                    _ => (1.0, 1.0),
                };
                if let [_, _, a, b, c, d, _, _] = e.args.as_mut_slice() {
                    scale_num(a, x)?;
                    scale_num(b, x)?;
                    scale_num(c, y)?;
                    scale_num(d, y)?;
                }
            } else if matches!(basis.as_str(), "CIRCLE" | "ELLIPSE") {
                for list in e.args.iter_mut().skip(2).take(2) {
                    if let Value::List(items) = list {
                        for item in items {
                            if let Value::Typed(k, v) = item
                                && k == "PARAMETER_VALUE"
                                && let Some(value) = v.first_mut()
                            {
                                scale_num(value, u.angle)?;
                            }
                        }
                    }
                }
            }
        }
        scale(e, u, is_2d)?;
    }
    Ok(UnitIndex {
        contexts,
        by_entity,
    })
}
