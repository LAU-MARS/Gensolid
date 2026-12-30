# Native XT geometry

`gensolid_xt::read_bytes` imports a supported XT schema into a B-rep and
checks every body. Use the returned model for solid operations. The separate
preview path can display geometry that the checked reader cannot yet import.

## Scope of the AutoMate reader

| Geometry | Supported cases | Important limits |
| --- | --- | --- |
| Rolling-ball blends | Constant-radius contacts, elliptic spines and selected intersections of offset supports with a recoverable XT chart | The longitudinal coordinate must be monotone on every chart span. Singular contacts within the requested interval can block construction. |
| Signed offsets | Rational patches, including supported periodic seams and tangent joins, and extruded spline profiles | The reader needs a continuous normal and a regular offset on the whole support. A focal singularity or an unresolved knot span blocks construction. |
| Spline intersections | Finite transverse branches of two tensor patches with a single-valued local parameter | Tangencies, competing roots and branches without an interval certificate can be rejected. |
| Toroidal sections | Regular branches of selected torus pairs and parallel-axis cylinder cuts of the positive radial sheet of a spindle | At a pole or grazing contact the regular branch formula may be undefined. |
| Revolved profiles | One-sided straight profiles and rational intersection charts for supported spline and conic profiles | A rational arc parameter replaces the angle only inside the intersection solver. Face trims keep their original coordinates. |
| Sharp blend guides | Selected straight and circular guides with a tangent support | A zero-radius auxiliary record can name a guide. It cannot stand in for an independent face. Arbitrary weights and variable radii remain unsupported. |

## Interpreting a result

The reader uses XT chart points to choose a branch of the support equations.
For a rolling-ball face, the XT chart fixes the longitudinal coordinate
by projection onto successive chord directions. The reader propagates
the chart scale through each join using the analytic tangent. It inverts
the projection on the original intersection and uses that same coordinate
for the face and its parameter curves. For supported cylinder and torus
intersections a paired limit record can identify a collapsed section.
The importer verifies its centre and both contacts separately. Derivative
bounds for regular trims stop at the last regular chart witness.

On spline offsets the reader checks regularity on each knot span and
normal continuity at joins. An isolated patch can pass those checks even
when a subsequent intersection with another offset has no certified branch.
For transverse plane cuts the reader can solve for one surface coordinate
when the plane residual is strictly monotone in that direction.

Each accepted intersection must agree with the ordered witnesses and limits.
For double-sided trims the spatial discrepancy must fit the edge's tolerance.
The AutoMate adapter can apply a bounded correction to an independent carrier
and retains the original geometry. The final body check runs after correction.

An error identifies the first failed step in the import. Resolving that step
can expose a later failure on another edge or face in the same file. A
successful body check covers the checks implemented by `gensolid-check`.
In particular it does not establish that every untrimmed surface is globally
injective or that a particular display mesh is free of shading artifacts.

## Focused tests

Run these commands from the workspace root.

```sh
cargo test --locked -p gensolid-geom --lib normal_offset
cargo test --locked -p gensolid-geom --lib quadric_section
cargo test --locked -p gensolid-geom --lib rolling_ball
cargo test --locked -p gensolid-geom --test native_spine_limits
cargo test --locked -p gensolid-geom --test native_patch_pair --test native_ray --test native_spindle
cargo test --locked -p gensolid-xt --lib
```
