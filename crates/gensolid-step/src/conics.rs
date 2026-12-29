//! Finite arcs of STEP 3D parabolas and the positive branch of hyperbolas.
//! Parameter conventions: ISO 10303-42, sections 4.5.28 and 4.5.29.
//! Both basis parameters are dimensionless. Only the axis lengths and
//! focal distance are scaled when normalizing the source geometry.

use std::collections::HashMap;

use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{BCurve, Curve};
use gensolid_math::{Frame, Interval, Point3, Sign, Vec3};

use crate::parse::{Instance, Value};
use crate::{cartesian, instance, placement};

type Data = HashMap<u32, Instance>;

#[derive(Clone, Copy)]
enum Conic {
    Parabola { focal: f64 },
    Hyperbola { major: f64, minor: f64 },
}

struct Carrier {
    axes: Frame,
    conic: Conic,
}

impl Carrier {
    fn read(data: &Data, id: u32, p: &Precision) -> Result<Self> {
        let e = instance(data, id)?;
        let (axis, conic) = match (e.type_name.as_str(), e.args.as_slice()) {
            ("PARABOLA", [Value::Str(_), Value::Ref(axis), Value::Num(focal)]) => {
                // STEP allows either sign of the focal distance.
                if focal.abs() <= p.degenerate_length() {
                    return Err(Error::degenerate(format!(
                        "STEP parabola #{id} focal distance is too small"
                    )));
                }
                (*axis, Conic::Parabola { focal: *focal })
            }
            (
                "HYPERBOLA",
                [
                    Value::Str(_),
                    Value::Ref(axis),
                    Value::Num(major),
                    Value::Num(minor),
                ],
            ) => {
                if *major <= p.degenerate_length() || *minor <= p.degenerate_length() {
                    return Err(Error::degenerate(format!(
                        "invalid STEP hyperbola axes in #{id}"
                    )));
                }
                (
                    *axis,
                    Conic::Hyperbola {
                        major: *major,
                        minor: *minor,
                    },
                )
            }
            _ => return Err(Error::parse(format!("invalid STEP conic #{id}"))),
        };
        let position = instance(data, axis)?;
        if position.type_name != "AXIS2_PLACEMENT_3D" {
            return Err(Error::unimplemented("STEP conic requires a 3D placement"));
        }
        let mut axes = placement(data, axis, p)?;
        if matches!(position.args.last(), Some(Value::Unset)) {
            // STEP first_proj_axis uses +X unless the principal axis is parallel.
            let x = if axes.z().cross(Vec3::X).length() <= p.angular() {
                Vec3::Y
            } else {
                Vec3::X
            };
            axes = Frame::new(axes.origin(), axes.z(), x, p)?;
        }
        Ok(Self { axes, conic })
    }

    fn point(&self, u: f64) -> Result<Point3> {
        let local = match self.conic {
            Conic::Parabola { focal } => Vec3::new(focal * u * u, 2.0 * (focal * u), 0.0),
            Conic::Hyperbola { major, minor } => Vec3::new(major * u.cosh(), minor * u.sinh(), 0.0),
        };
        let world = self.axes.to_world(local);
        if !world.is_finite() {
            return Err(Error::invalid_argument("non-finite STEP conic trim point"));
        }
        Ok(world)
    }

    fn parameter(&self, point: Point3, p: &Precision) -> Result<f64> {
        // The y coordinate is one-to-one on each supported STEP conic.
        let y = self.axes.to_local(point).y;
        let u = match self.conic {
            Conic::Parabola { focal } => (y / focal) * 0.5,
            Conic::Hyperbola { minor, .. } => (y / minor).asinh(),
        };
        // A wrong branch or an out-of-plane point must not be snapped onto
        // the selected hyperbola merely because its y coordinate matches.
        if self.point(u)?.distance(point) > p.linear() {
            return Err(Error::invalid_argument("STEP trim point is off its conic"));
        }
        Ok(u)
    }

    fn selector(&self, data: &Data, v: &Value, p: &Precision) -> Result<f64> {
        let Value::List(items) = v else {
            return Err(Error::parse("expected STEP conic trim list"));
        };
        let mut parameter = None;
        let mut point = None;
        for item in items {
            match item {
                Value::Ref(id) if point.is_none() => point = Some(cartesian(data, *id)?),
                Value::Typed(kind, args) if kind == "PARAMETER_VALUE" && parameter.is_none() => {
                    let [Value::Num(value)] = args.as_slice() else {
                        return Err(Error::parse("invalid conic trim parameter"));
                    };
                    parameter = Some(*value);
                }
                _ => return Err(Error::parse("invalid or repeated STEP conic trim selector")),
            }
        }
        match (point, parameter) {
            (Some(point), None) => self.parameter(point, p),
            (Some(point), Some(u)) if self.point(u)?.distance(point) > p.linear() => Err(
                Error::invalid_argument("inconsistent STEP conic trim selectors"),
            ),
            (_, Some(u)) => Ok(u),
            _ => Err(Error::parse("empty STEP conic trim selector")),
        }
    }

    fn arc(&self, a: f64, b: f64, sense: bool, trim: bool, p: &Precision) -> Result<Curve> {
        let sign = (Interval::point(b) - Interval::point(a)).sign();
        let expected = if sense {
            Sign::Positive
        } else {
            Sign::Negative
        };
        if sign != Some(expected) {
            return Err(Error::invalid_argument(
                "STEP conic bounds disagree with sense or have no span",
            ));
        }
        let start = self.point(a)?;
        let end = self.point(b)?;
        if start.distance(end) <= p.degenerate_length() {
            return Err(Error::degenerate("collapsed STEP conic arc"));
        }
        // A quadratic Bezier's middle pole is the intersection of its end
        // tangents. For a hyperbola, the half-sum and half-difference identities
        // for sinh/cosh give the homogeneous pole (C(mid),cosh(half_width))
        // in the local frame. This preserves the exact locus, with a rational
        // reparameterization of the interior of the hyperbolic arc.
        let (middle, weights) = match self.conic {
            Conic::Parabola { focal } => {
                (Vec3::new(focal * a * b, focal * a + focal * b, 0.0), None)
            }
            Conic::Hyperbola { major, minor } => {
                let mid = a.midpoint(b);
                let weight = ((b - a) * 0.5).cosh();
                (
                    Vec3::new(
                        major * mid.cosh() / weight,
                        minor * mid.sinh() / weight,
                        0.0,
                    ),
                    Some(vec![1.0, weight, 1.0]),
                )
            }
        };
        let (lo, hi) = if trim { (0.0, (b - a).abs()) } else { (a, b) };
        let knots = vec![lo, lo, lo, hi, hi, hi];
        let points = vec![start, self.axes.to_world(middle), end];
        Ok(Curve::BCurve(BCurve::new(2, knots, points, weights)?))
    }
}

pub(crate) fn trimmed(
    data: &Data,
    id: u32,
    a: &Value,
    b: &Value,
    sense: bool,
    p: &Precision,
) -> Result<Curve> {
    let carrier = Carrier::read(data, id, p)?;
    let start = carrier.selector(data, a, p)?;
    let end = carrier.selector(data, b, p)?;
    carrier.arc(start, end, sense, true, p)
}

pub(crate) fn between(data: &Data, id: u32, a: Point3, b: Point3, p: &Precision) -> Result<Curve> {
    let carrier = Carrier::read(data, id, p)?;
    let start = carrier.parameter(a, p)?;
    let end = carrier.parameter(b, p)?;
    carrier.arc(start, end, true, false, p)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{StepOptions, parse::parse_document, read_step};
    use proptest::prelude::*;

    const FILE: &str = "ISO-10303-21;
        HEADER;
        FILE_DESCRIPTION(('Conics'),'2;1');
        FILE_NAME('part','',('author'),('org'),'','','');
        FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
        ENDSEC;
        DATA;
        #1=CARTESIAN_POINT('',(0.,0.,0.));
        #2=AXIS2_PLACEMENT_3D('',#1,$,$);
        #3=PARABOLA('',#2,2.);
        #4=HYPERBOLA('',#2,4.,3.);
        #5=CARTESIAN_POINT('',(5.,-2.25,0.));
        #6=CARTESIAN_POINT('',(5.,2.25,0.));
        #7=VERTEX_POINT('',#5);
        #8=VERTEX_POINT('',#6);
        #9=EDGE_CURVE('',#8,#7,#4,.F.);
        #10=CONNECTED_EDGE_SET('',(#9));
        #11=EDGE_BASED_WIREFRAME_MODEL('',(#10));
        #12=TRIMMED_CURVE('',#3,(PARAMETER_VALUE(2.)),(PARAMETER_VALUE(-1.)),.F.,.PARAMETER.);
        #13=GEOMETRIC_CURVE_SET('',(#12));
        ENDSEC;
        END-ISO-10303-21;";

    #[test]
    fn edge_and_reversed_parameter_trim_are_checked_wires() -> Result<()> {
        let doc = read_step(FILE, StepOptions::default())?;
        let p = Precision::DEFAULT;
        for (item, start, midpoint, end) in [
            (
                11,
                Point3::new(5., -2.25, 0.),
                Point3::new(4., 0., 0.),
                Point3::new(5., 2.25, 0.),
            ),
            (
                13,
                Point3::new(8., 8., 0.),
                Point3::new(0.5, 2., 0.),
                Point3::new(2., -4., 0.),
            ),
        ] {
            let body = doc.bodies[&item];
            assert!(gensolid_check::check_body(&doc.model, body, &Default::default())?.is_valid());
            let edges = doc.model.body_edges(body)?;
            assert_eq!(edges.len(), 1);
            let id = doc
                .model
                .edge(edges[0])?
                .curve
                .ok_or_else(|| Error::internal("missing wire curve"))?;
            let Curve::BCurve(c) = doc.model.geom().curve(id)? else {
                return Err(Error::internal("expected bounded quadratic"));
            };
            assert_eq!(c.degree(), 2);
            let r = c.range();
            assert!(c.eval(r.lo).point.distance(start) <= p.linear());
            assert!(c.eval(r.lo.midpoint(r.hi)).point.distance(midpoint) <= p.linear());
            assert!(c.eval(r.hi).point.distance(end) <= p.linear());
        }
        Ok(())
    }

    #[test]
    fn inconsistent_selectors_wrong_branch_and_collapsed_bounds_are_refused() -> Result<()> {
        let data = parse_document(FILE)?;
        let p = Precision::DEFAULT;
        let a = Value::List(vec![Value::Ref(5)]);
        let b = Value::List(vec![Value::Ref(6)]);
        let bad = Value::List(vec![
            Value::Ref(5),
            Value::Typed("PARAMETER_VALUE".to_owned(), vec![Value::Num(0.0)]),
        ]);
        assert!(trimmed(&data, 4, &a, &b, true, &p).is_ok());
        assert!(trimmed(&data, 4, &a, &b, false, &p).is_err());
        assert!(trimmed(&data, 4, &bad, &b, true, &p).is_err());
        assert!(trimmed(&data, 4, &a, &a, true, &p).is_err());
        assert!(
            between(
                &data,
                4,
                Point3::new(-5., -2.25, 0.),
                Point3::new(5., 2.25, 0.),
                &p
            )
            .is_err()
        );
        Ok(())
    }

    proptest! {
        #[test]
        fn polynomial_and_rational_quadratics_follow_the_conic(
            x in -4.0f64..4.0, y in -4.0f64..4.0, angle in -3.0f64..3.0,
            size in 2.0f64..8.0, a in -2.0f64..0.0, b in 0.25f64..2.0,
            t in 0.0f64..1.0, hyperbola in any::<bool>(), reversed in any::<bool>()) {
            let p=Precision::DEFAULT;
            let axes=Frame::new(Point3::new(x,y,1.),Vec3::new(x,y,1.),
                Vec3::new(angle.sin(),angle.cos(),0.),&p)?;
            let conic=if hyperbola {Conic::Hyperbola{major:size,minor:2.0*size}} else {Conic::Parabola{focal:-size}};
            let c=Carrier{axes,conic};
            let (start,end)=if reversed{(b,a)}else{(a,b)};
            let Curve::BCurve(arc)=c.arc(start,end,!reversed,true,&p)? else {return Err(TestCaseError::fail("missing conic arc"));};
            let local=axes.to_local(arc.eval(arc.range().hi*t).point);
            let residual=if hyperbola{
                local.x-size*(local.y/(2.0*size)).hypot(1.0)
            }else{
                local.x+local.y*local.y/(4.0*size)
            };
            prop_assert!(residual.abs()<=p.linear() && local.z.abs()<=p.linear());
            let mut near=Carrier{axes,conic:Conic::Parabola{focal:size*p.degenerate_length()}};
            prop_assert!(near.arc(-1.,1.,true,true,&p).is_ok());
            near.conic=Conic::Parabola{focal:p.degenerate_length()};
            prop_assert!(near.arc(0.,0.125,true,true,&p).is_err());
        }
    }
}
