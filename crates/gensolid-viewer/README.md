# Gensolid Viewer

**English** | [简体中文](README.zh-CN.md)

Open a STEP assembly in a native window to inspect its structure, select individual parts and isolate repeated components. The desktop viewer uses winit for the window, wgpu for rendering and egui for the assembly tree and controls.

The same Cargo package also builds `gensolid-viewer`, the default JSON scene generator for the [web viewer](../../viewer/). The desktop executable requires the `native` feature.

## Run on Windows

From the repository root, run the following command in PowerShell. With no file argument, the viewer opens the [flanged bearing example](examples/assembly.md) with 7 prototypes and 39 instances.

```powershell
cargo run --locked --release -p gensolid-viewer `
    --features native --bin gensolid-viewer-native
```

To open your own file, drag a `.step` or `.stp` file into the window, click **Open STEP** or press **Ctrl+O**. You can also pass a file path to the built executable.

```powershell
.\target\release\gensolid-viewer-native.exe `
    .\crates\gensolid-viewer\examples\assembly.step
```

## Viewport controls

| Action | Control |
|---|---|
| Orbit | Drag with the left mouse button. |
| Pan | Drag with the right or middle mouse button. |
| Zoom | Scroll the mouse wheel over the point of interest. |
| Fit the assembly | Double-click the viewport or press **F**. |
| Select an instance | Click a part in the viewport or its entry in the assembly tree. Press **Esc** to clear the selection. |
| Hide or isolate | Select an instance and press **H** to hide it, or click **Isolate** below the tree to show only that instance. |
| Restore visibility | Click **Show all** above the tree. |
| Change the view | Choose **Iso**, **Front**, **Top** or **Right**. Switch between **Edges**, **Solid** and **Wire** on the toolbar. |

## Performance readings

The lower-left corner identifies the graphics backend and GPU. The upper-right corner of the viewport shows two readings.

- **FPS** measures the rate at which wgpu presents frames. The viewer updates the reading about twice a second. Vertical sync limits the rate to the display refresh rate. Continuous drawing pauses when the window loses focus. The counter restarts when focus returns.
- **VRAM** shows memory used across the entire rendering GPU and its total capacity in MiB. A background thread samples NVIDIA's NVML once a second on Windows and Linux. The viewer shows **Unavailable** if the driver interface is missing, the GPU is unsupported or multiple identical cards prevent a unique match.

## STEP support and limits

- The [STEP importer](src/import/step.rs) reads ASCII or UTF-8 files through [StepReader](../gensolid-step/src/document.rs). It supports solids and sheets that the reader can transfer and the mesher can tessellate. Lengths are converted to millimetres. Files without a length unit are interpreted in millimetres. Only colours assigned directly to a geometry item apply to the whole prototype.
- A background thread loads the entire assembly and retains the source document, assembly paths and cumulative rigid transforms. Each prototype has one local mesh. The [renderer](src/render/mod.rs) draws its visible instances in batches. If loading fails, the viewer displays the error and keeps the previous document open.
- The complete scene must fit in system memory and GPU memory. Both scenes can be resident briefly when opening a new file. The CPU tests bounding boxes and display triangles for selection. Display meshes are used only for preview and interaction.
- The 100,000-instance test draws an array of copies of one STEP block and checks visibility. It does not measure load time, memory use or frame rates for industrial assemblies. The [architecture and roadmap](../../docs/native-viewer-architecture.md) describe planned culling, levels of detail and uploads spread across frames.

## Tests

Run the scene, STEP import and assembly tests from the repository root.

```powershell
cargo test --locked --release -p gensolid-viewer --features native `
    --lib --bins --test step_instances
```

With a working GPU adapter, run the offscreen tests. They read back pixels to verify placement, selection and visibility.

```powershell
cargo test --locked --release -p gensolid-viewer --features native `
    --test offscreen -- --ignored --nocapture
```

Check the default JSON entry point and scene library without desktop features.

```powershell
cargo test --locked -p gensolid-viewer --no-default-features --lib --bins
```
