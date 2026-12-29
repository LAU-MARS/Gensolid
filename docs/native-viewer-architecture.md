# Gensolid native viewer architecture

**English** | [简体中文](native-viewer-architecture.zh-CN.md)

**The native viewer opens STEP assemblies, renders them on the GPU and lets you interact with individual instances.** See the [run instructions](../crates/gensolid-viewer/README.md). The desktop application uses winit for the window and wgpu for both the model and the egui interface. It runs without a browser, Python server or JSON bridge.

| Current implementation | Responsibilities |
|---|---|
| [import/step.rs](../crates/gensolid-viewer/src/import/step.rs) | Imports the whole document, converts lengths to millimetres, builds one local mesh per prototype and retains the source document and item colours. |
| [scene/](../crates/gensolid-viewer/src/scene/) | Stores prototypes, occurrences, assembly paths and bounding boxes. Provides the orthographic camera and CPU picking. |
| [render/](../crates/gensolid-viewer/src/render/) | `geometry.rs` packs vertices. `stage.rs` uploads geometry in pages and groups instances by prototype. `mod.rs` and `cad.wgsl` draw solids and edges. |
| [bin/gensolid-viewer-native/](../crates/gensolid-viewer/src/bin/gensolid-viewer-native/) | `app.rs` and `document.rs` handle events and background imports. `graphics.rs` manages the device and presentation. `metrics.rs` tracks frame rate and device-wide GPU memory use. `ui/` provides the virtualised assembly tree, visibility controls and views. |
| [Tests](../crates/gensolid-viewer/tests/) | `step_instances.rs` checks assembly transfer. `offscreen.rs` checks rendered pixels, including a case with 100,000 placements of a single block. |

The worker hands the complete document to the window thread in one operation. The CPU and GPU both keep the entire scene resident. The renderer centres each prototype’s geometry on its local bounds and stores instance translations relative to the assembly centre. Orbiting updates only the camera. Changing selection or visibility rewrites the visible instance buffer.

Performance on large industrial assemblies still needs to be measured. The sections below distinguish the current implementation from the proposed design for larger models.

## 1. Package structure and planned extensions

All viewer source files, shaders, tests and benchmarks belong to the existing [`crates/gensolid-viewer`](../crates/gensolid-viewer/) package. One `Cargo.toml` and one library target serve the default JSON program, the `xt_preview` example and the optional desktop binary. The workspace needs no additional members.

The directory tree shows the proposed layout. The table above lists the files in use today.

```text
crates/gensolid-viewer/
  Cargo.toml                              Existing package with the native feature and desktop binary
  src/
    main.rs                               Default JSON scene program
    lib.rs                                Shared library entry point
    xt_mesh.rs + xt_mesh/                 Existing per-face XT display logic
    import/
      mod.rs                              Common import results and diagnostics
      step.rs                             Prototypes, placements, units and source entity mappings
      xt.rs                               XT import, mesh and wireframe fallbacks
    scene/
      mod.rs                              Public scene interface
      ids.rs                              Document version and IDs for prototypes, instances and nodes
      assembly.rs                         Assembly tree, instance table and hierarchical visibility
      mesh.rs                             Local display meshes, edges, provenance and quality
      camera.rs                           Orbit camera, projection and fit to window
      bvh.rs                              World bounds, spatial hierarchy and updates
      visibility.rs                       Frustum culling, screen-space error and LOD selection
      frame.rs                            Visible instances, draw batches and missing resource requests
      selection.rs                        Selection, isolation and assembly path lookup
    render/
      mod.rs                              Public rendering interface
      device.rs                           Adapter, device capabilities and recovery from device loss
      renderer.rs                         Frame encoding, submission and statistics
      arena.rs                            GPU buffer pages, allocation and deferred reclamation
      instances.rs                        Camera-relative transforms, instance IDs and incremental uploads
      passes/{mod,solid,edges,pick}.rs    Solids, original edges and on-demand picking
      shaders/{solid,edges,pick}.wgsl
    bin/gensolid-viewer-native/
      main.rs                             Window startup, command line and error exits
      app.rs                              Window events, redraws and document switching
      graphics.rs                         Device, presentation surface and UI rendering
      metrics.rs                          Frame timing and device-wide GPU memory sampling
      ui/{mod,tree,inspector}.rs          Virtualised assembly tree, properties and validation status
      document.rs                         Exact model and prototype-to-BodyId mapping
      jobs.rs                             Bounded job queue, priorities and cancellation
      cache.rs                            Disk cache, CPU residency and invalidation
  examples/xt_preview.rs                  Existing XT example and JSON protocol
  tests/{identity,transforms,visibility}.rs
  tests/{step_instances,xt_preview,offscreen}.rs
  benches/assembly.rs                     Synthetic scene benchmarks that run without a GPU
```

### Module boundaries

The desktop application combines three library modules through `gensolid_viewer::{import, scene, render}`. Keep helper types private where possible. Use `pub(crate)` for types shared between modules and expose only the entry points used by the desktop binary, examples and external tests.

```text
Desktop ──→ import ──→ scene ←── render ←── Desktop
              │          │          │
              │          │          └── wgpu
              │          └── gensolid-core, gensolid-math
              └── gensolid-step, gensolid-xt, gensolid-topo,
                  gensolid-check, gensolid-mesh, crate::xt_mesh
```

The desktop application owns the window and presentation surface. `render` accepts a render target, including an offscreen texture. It consumes display data and leaves STEP and XT parsing to the import layer. `scene` is independent of wgpu, windowing and file format types. The B-rep libraries remain independent of the viewer and display meshes. Modelling, Boolean operations, intersection solving and exact measurements never use display meshes.

### Build options and entry points

The relevant entries in [Cargo.toml](../crates/gensolid-viewer/Cargo.toml) keep desktop dependencies optional.

```toml
[package]
default-run = "gensolid-viewer"

[features]
default = []
native = [
    "dep:gensolid-step", "dep:gensolid-mesh",
    "dep:wgpu", "dep:bytemuck", "dep:pollster", "dep:nvml-wrapper",
    "dep:winit", "dep:egui", "dep:egui-winit", "dep:egui-wgpu", "dep:rfd",
]

[[bin]]
name = "gensolid-viewer-native"
path = "src/bin/gensolid-viewer-native/main.rs"
required-features = ["native"]
```

Cargo discovers `src/main.rs` automatically. By default `src/lib.rs` exports `xt_mesh` and the CPU-only `scene` module. The `#[cfg(feature = "native")]` attribute gates `import`, `render` and their integration tests. The desktop binary declares `native` as a required feature. `gensolid-mesh` remains a development dependency so `xt_preview` builds without the desktop feature. The same workspace version is also an optional runtime dependency.

| Target | Command |
|---|---|
| Default JSON scene program | `cargo run -p gensolid-viewer` |
| AutoMate XT example | `cargo build --locked --release -p gensolid-viewer --example xt_preview` |
| Desktop window | `cargo run -p gensolid-viewer --features native --bin gensolid-viewer-native -- model.step` |

The Web viewer continues to call the existing program and example. Builds with `native` disabled skip the windowing and GPU dependencies. If another frontend needs import or rendering independently, the package can split these features later.

## 2. Proposed data ownership and interfaces

| Object | Owner | Lifetime and updates |
|---|---|---|
| `StepDocument` or XT model and diagnostics | Desktop document worker | Open, replace or close a document. |
| `Prototype` | Scene | One geometry definition per source item within a document. All its instances share the local bounds and mesh key. |
| `Occurrence` | Scene | Each placement has its own transform, parent node and instance state. |
| `MeshChunk` | CPU cache | Generate by prototype, revision, display settings, level of detail (LOD) and chunk. |
| `FramePlan` | Scene | Update when the camera, visibility, selection or resource residency changes. |
| GPU buffers, pipelines and picking textures | Renderer | Update on upload, eviction, viewport change or device recreation. |

The following Rust types illustrate the proposed interfaces. IDs are valid within one document version. The examples omit imports, constructors and some fields.

```rust
// src/scene/
pub struct PrototypeId(pub u32);
pub struct OccurrenceId(pub u32);
pub struct NodeId(pub u32);

pub struct Occurrence {
    pub prototype: PrototypeId,
    pub node: NodeId,
    pub world_from_local: Frame,
}

pub struct MeshKey {
    pub document_epoch: u64,
    pub prototype: PrototypeId,
    pub revision: u64,
    pub lod: u8,
    pub chunk: u32,
}

pub struct MeshChunk {
    pub key: MeshKey,
    pub local_origin: Point3,
    pub positions: Vec<[f32; 3]>,
    pub normals: Vec<[f32; 3]>,
    pub triangles: Vec<[u32; 3]>,
    pub edges: Vec<[u32; 2]>,
}

pub struct DrawBatch {
    pub mesh: MeshKey,
    pub material: MaterialId,
    pub instances: std::ops::Range<u32>,
}

pub struct FramePlan {
    pub document_epoch: u64,
    pub frame_id: u64,
    pub visible: Vec<OccurrenceId>,
    pub batches: Vec<DrawBatch>,
    pub requests: Vec<MeshKey>,
}
```

`DrawBatch.instances` indexes a range of the current frame’s `visible` list. Multiple chunks and materials can reference the same instances. The renderer reads the scene’s instance table and updates its own GPU copy as needed. Picking returns a stable `OccurrenceId` because positions in the visible list can change every frame.

Change `MeshKey.revision` when geometry or meshing parameters change. Moving, hiding or selecting an instance updates only its instance data. For the persistent disk cache, key entries by source file content, source geometry item, import options, mesh settings and format version. This keeps temporary IDs local to their process.

```rust
// Main interfaces. Result is gensolid_core::Result.
pub trait ScenePlanner {
    fn plan_frame(&mut self, camera: &Camera, resident: &ResidentSet,
                  budget: &FrameBudget) -> Result<FramePlan>;
}

// src/render/
pub trait RenderBackend {
    fn upload(&mut self, mesh: &MeshChunk) -> Result<()>;
    fn render(&mut self, target: &wgpu::TextureView, camera: &Camera,
              instances: &InstanceTable, plan: &FramePlan) -> Result<FrameStats>;
    fn request_pick(&mut self, request: PickRequest) -> Result<()>;
    fn poll_pick(&mut self) -> Result<Option<PickResult>>;
}
```

These traits describe how responsibilities are divided. The first implementation can define the methods directly on concrete types. The assembly tree, camera and resource planning can each be tested on the CPU.

## 3. From file to first frame

### STEP import

1. The document worker calls [StepReader::new](../crates/gensolid-step/src/document.rs) to parse the entire file and expand the assembly. The viewer reads the assembly and metadata after transfer. A future implementation could publish a lightweight assembly index first.
2. Traverse `occurrences` in [assembly order](../crates/gensolid-step/src/assembly.rs). Identify a prototype by the document version and `item`. Give each placement a dense ID. For reverse lookup, retain `root + path + item` and a sequence number for duplicate paths where needed. Build the tree from path prefixes. One product node may have several geometry items. A product name, product number or `BodyId` alone cannot identify an instance.
3. The viewer calls `reader.transfer(&[])` once for the full selection. It associates each placement with the prototype’s local body by `item`, equivalent to looking up `doc.bodies.get(&occurrence.item)`. Handles are valid only in their owning `doc.model`. The current transfer operation copies and filters the assembly, so calling it per instance would repeat that work. If any selected item fails to import, preserve the diagnostic and report the import as incomplete.
4. The viewer calls [body_tessellate_with_edges](../crates/gensolid-mesh/src/trimmed.rs) once per prototype. The planned LOD system would do this once per requested level. Triangles and the original edges share vertices. The kernel’s `Tolerance` API sets the display chord tolerance. Normal calculation and vertex splitting at sharp edges use prototype-local coordinates and preserve the original edge definitions. The renderer checks integer conversions and packs whole prototypes into GPU pages. It currently returns an error if a single prototype exceeds index or device buffer limits. A future implementation could split large prototypes into chunks.
5. `StepOccurrence.transform` already includes the entire chain of transforms to the root. The reader normalises vertex coordinates and translations to the requested unit. Apply the transform once, without reapplying parent matrices or unit conversions. Missing units default to millimetres. A future version should retain a diagnostic for this case. World transforms and bounding boxes use double precision. Before converting instance translations to single precision for upload, the renderer subtracts the assembly centre. The planned design would use the camera origin instead.

Deferred import by prototype will need a STEP API that fetches geometry items in batches without expanding or copying the entire assembly tree for each batch. A disk cache for preprocessed data can independently speed up subsequent opens.

### Planned XT import

Follow the validation and display fallback rules of [xt_preview](../crates/gensolid-viewer/examples/xt_preview.rs). Both the example and desktop application should share [read_display_mesh](../crates/gensolid-viewer/src/xt_mesh.rs). Put shared quality checks in the default `xt_mesh` module and pass them slices of vertices and indices. Keep JSON encoding and decoding in the existing example. On the desktop, `import::xt` should prefer meshes of checked bodies and fall back to per-face display or wireframe as needed. Preserve diagnostics for missing faces, unpaired edges, missing edges and import errors.

Record body validation status and display coverage separately. Enable exact operations only on bodies that have passed the relevant checks. For XT files with incomplete assembly relationships, show only the known hierarchy. Limit selection on merged display meshes to parts that can still be identified.

## 4. Planned frame loop, memory management and selection for large assemblies

```text
Workers → bounded result queue → assembly index, diagnostics and CPU mesh cache
CPU mesh cache → uploads across frames and evictions → GPU residency table

Window events → camera and visibility → frustum culling → LOD selection + GPU residency table
  → FramePlan
    ├─ Ready batches → solids, edges and on-demand picking
    └─ Missing resources → CPU cache lookup
                           ├─ Hit  → upload queue
                           └─ Miss → background job queue
```

- **Lifecycle.** The main thread manages the window, UI, scene and GPU submissions. The document worker owns the exact model. Send only messages that own their data. On file changes, increment `document_epoch`, cancel old jobs and discard stale uploads and pick results. The current foreground window redraws continuously to measure frame rate. Future versions could redraw on events when idle.
- **Memory budgets.** Set separate limits on CPU mesh storage, queued upload bytes, GPU geometry pages and bytes uploaded per frame. Apply backpressure to the job queue based on byte counts. Prioritise visible and selected resources. Evict high-detail pages for hidden parts first. Reclaim in-flight GPU pages only after submission completes. If the budget runs out, keep a lower-detail representation or explicitly mark the resource as missing.
- **Draw cost.** Add a CPU bounding volume hierarchy (BVH) to the existing instanced renderer. Choose LOD by screen-space error as the camera moves. During interaction, allow the renderer to skip distant edges. Repeated parts share geometry. Scenes with many unique parts also need chunking, culling and batching. Introduce GPU culling and indirect drawing only after benchmarks identify submission or culling as a bottleneck.
- **Picking.** On each click, the current CPU picker filters by bounding box and tests display triangles. A future GPU picker could draw integer instance IDs on demand and read them back asynchronously. Track the document version, frame ID and request sequence number to discard stale results. Face and edge picking require a mapping from display primitives to source topology recorded during meshing. Neither existing mesh format provides a complete mapping. Never infer topology from a simplified mesh.
- **Errors.** Model and resource operations return errors carrying an `ErrorCode`. After device loss, rebuild GPU resources and re-upload them in residency priority order. Report an explicit diagnostic when an exact operation is unavailable. Topological decisions in the kernel follow the project’s predicate and precision rules.

## 5. Implementation stages and acceptance criteria

| Stage | Deliverables | What to verify |
|---|---|---|
| 1. Basic desktop viewer | Open a STEP file in a native window. Draw solids and edges. Orbit, zoom and fit to the window. | Place a prototype twice. Generate and upload its local mesh once. Check both placements and their units. |
| 2. Assembly interaction | Virtualised tree, instance picking, hiding, isolation, properties and diagnostics. | Hiding one screw leaves other instances of the same prototype visible. Switching documents invalidates old results. |
| 3. Format support and loading | XT validation and display fallbacks, disk cache, cancellable jobs and uploads across frames. | Compare coverage and diagnostics with the original XT example. Mesh previews preserve the body validation result. |
| 4. Large assemblies | BVH, LOD, residency budgets and stress tests. | Record time to first frame, peak working set, GPU memory use, draw batches, triangles per frame, frame intervals and 95th-percentile picking latency. |

For a benchmark of 100,000 instances, cover at least three cases with 1, 10,000 and 100,000 distinct prototypes. Use a fixed camera path for overview, close-up and cutaway views that expose interior geometry. Measure cold starts and warm caches separately, with solids alone and with edges enabled. Synthetic scenes test individual parts of the pipeline. Final acceptance requires real industrial assemblies on the target GPU.

Follow the workspace’s Rust 1.88 minimum, 2024 edition and lint settings. Check version compatibility and licences when adding dependencies. Scene tests can run without a GPU. Record offscreen rendering results and hardware performance measurements separately. In addition to the workspace checks, test both the default and desktop configurations.

```sh
cargo test --locked -p gensolid-viewer --all-targets
cargo test --locked -p gensolid-viewer --features native --all-targets
cargo clippy --locked -p gensolid-viewer --features native --all-targets -- -D warnings
cargo test --locked -p gensolid-viewer --features native --test offscreen -- --ignored --nocapture
```
