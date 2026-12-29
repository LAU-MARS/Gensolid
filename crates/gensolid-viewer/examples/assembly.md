# Open flanged bearing

**English** | [简体中文](assembly.zh-CN.md)

Start [Gensolid Viewer](../README.md) without a file argument to open this assembly.

[The STEP example](assembly.step) is an original viewer fixture in millimetres.
The mounting flange spans 124 mm in X and Y. The assembly extends from
Z = −2 mm at the bolt ends to Z = 30 mm at the top of the inner race.
The ball cage and threads are omitted to expose the rolling elements.

The root representation (#850) places three concentric parts, twelve
13 mm balls on a 55 mm pitch circle and eight fastener stacks on a 104 mm
pitch circle. Each stack (#760) shares one washer, shank and chamfered
hex head definition. Successive stacks rotate by 45° about Z.

From the repository root, inspect all seven checked solids and 39
occurrences, then select just the second fastener (three occurrences).

```sh
cargo run --locked -p gensolid-step --example step_reader -- crates/gensolid-viewer/examples/assembly.step
cargo run --locked -p gensolid-step --example step_reader -- crates/gensolid-viewer/examples/assembly.step 821
```
