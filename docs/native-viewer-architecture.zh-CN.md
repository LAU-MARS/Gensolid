# Gensolid 原生 Viewer 代码架构

[English](native-viewer-architecture.md) | **简体中文**

**首版已实现 STEP 装配读取、原生绘制与单实例交互。** 见[运行说明](../crates/gensolid-viewer/README.zh-CN.md)。桌面程序以 winit 创建窗口，以 wgpu 绘制模型和 egui，运行时无需浏览器、Python 服务或 JSON 中转。

| 现有实现 | 当前职责 |
|---|---|
| [import/step.rs](../crates/gensolid-viewer/src/import/step.rs) | 全文导入，统一为毫米，每个原型生成一份局部网格，保留源文档与颜色 |
| [scene/](../crates/gensolid-viewer/src/scene/) | 原型、实例、装配路径、包围盒、正交相机和 CPU 拾取 |
| [render/](../crates/gensolid-viewer/src/render/) | `geometry.rs` 压缩顶点，`stage.rs` 分页上传几何并按原型组织实例，`mod.rs` 与 `cad.wgsl` 绘制实体和边线 |
| [bin/gensolid-viewer-native/](../crates/gensolid-viewer/src/bin/gensolid-viewer-native/) | `app.rs` 和 `document.rs` 处理事件和后台导入，`graphics.rs` 管理设备与呈现，`metrics.rs` 采集帧率与整卡显存数据，`ui/` 提供虚拟化装配树、显隐和视图操作 |
| [测试](../crates/gensolid-viewer/tests/) | `step_instances.rs` 验证装配转换，`offscreen.rs` 验证绘制结果，包括同一方块的 10 万次放置 |

当前工作线程完成整个文档后一次交给窗口，CPU 和 GPU 保留完整场景。几何按原型局部中心重定位，实例平移相对装配中心存储，旋转视角时只更新相机。选中或显隐变化时重写可见实例缓冲。大型工业装配的性能尚待实测。下文保留目标架构，明确后续的分层和接口。

## 1. 单包工程结构与扩展规划

所有新增的 Viewer 源码、着色器、测试和基准都放在现有 [`crates/gensolid-viewer`](../crates/gensolid-viewer/) 内。复用一份 `Cargo.toml` 和一个库目标，保留默认 JSON 程序与 `xt_preview` 示例，增加一个按需构建的原生桌面程序。工作区不增加成员。

以下目录树是扩展规划，当前实现见上表。

```text
crates/gensolid-viewer/
  Cargo.toml                              现有包，新增 native feature 和桌面目标
  src/
    main.rs                               现有 JSON 场景程序，仍为默认入口
    lib.rs                                共享库入口
    xt_mesh.rs + xt_mesh/                 现有 XT 按面显示逻辑
    import/
      mod.rs                              统一导入结果与诊断
      step.rs                             原型、放置、单位及源实体映射
      xt.rs                               XT 导入与网格、线框回退
    scene/
      mod.rs                              对外导出场景接口
      ids.rs                              文档版本、原型、实例和节点 ID
      assembly.rs                         装配树、实例表、层级显隐
      mesh.rs                             局部显示网格、边线、来源和质量
      camera.rs                           轨道相机、投影、适合窗口
      bvh.rs                              世界包围盒、空间层级、更新
      visibility.rs                       视锥剔除、屏幕误差、LOD 选择
      frame.rs                            可见实例、绘制分组、缺失资源请求
      selection.rs                        选择集、隔离、反查装配路径
    render/
      mod.rs                              对外导出渲染接口
      device.rs                           适配器、设备能力、设备丢失恢复
      renderer.rs                         帧编码、提交、统计
      arena.rs                            GPU 缓冲分页、分配、延迟回收
      instances.rs                        相机相对变换、实例 ID、增量上传
      passes/{mod,solid,edges,pick}.rs    实体、原始边线、按需拾取
      shaders/{solid,edges,pick}.wgsl
    bin/gensolid-viewer-native/
      main.rs                             原生窗口启动、命令行、错误退出
      app.rs                              窗口事件、重绘、文档切换
      graphics.rs                         设备、呈现表面与界面绘制
      metrics.rs                          帧率计时与整卡显存采样
      ui/{mod,tree,inspector}.rs          虚拟化装配树、属性、检查状态
      document.rs                         精确模型、原型与 BodyId 的关联
      jobs.rs                             有界任务队列、优先级、取消
      cache.rs                            磁盘缓存、CPU 驻留与失效
  examples/xt_preview.rs                  保留现有 XT 示例和 JSON 协议
  tests/{identity,transforms,visibility}.rs
  tests/{step_instances,xt_preview,offscreen}.rs
  benches/assembly.rs                      无显卡可运行的合成场景基准
```

### 模块边界

桌面程序通过 `gensolid_viewer::{import, scene, render}` 组合共享库的三个模块。模块内部的辅助类型尽量保持私有，跨模块使用 `pub(crate)`，只有桌面程序、示例和外部测试需要的入口才对外公开。

```text
桌面入口 ──→ import ──→ scene ←── render ←── 桌面入口
              │           │          │
              │           │          └── wgpu
              │           └── gensolid-core、gensolid-math
              └── gensolid-step、gensolid-xt、gensolid-topo、
                  gensolid-check、gensolid-mesh、crate::xt_mesh
```

桌面入口持有窗口和呈现表面，`render` 接受渲染目标，也可以绘制到离屏纹理。`scene` 不引用 wgpu、窗口和文件格式类型。`render` 只接收显示数据，不解析 STEP 或 XT。原有 B-rep 库不反向依赖 Viewer 或显示网格。显示网格不参与建模、布尔、交线求解或精确测量。

### 构建与现有入口

以下为当前 [Cargo.toml](../crates/gensolid-viewer/Cargo.toml) 的入口配置。桌面依赖按需启用。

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

`src/main.rs` 继续由 Cargo 自动发现。`src/lib.rs` 默认导出 `xt_mesh` 和纯 CPU 的 `scene`，用 `#[cfg(feature = "native")]` 控制 `import`、`render` 和相应集成测试。桌面程序单独声明所需功能。现有 `gensolid-mesh` 开发依赖保留，另在普通依赖中按工作区版本声明为可选，保证 `xt_preview` 不需要开启桌面功能。

| 用途 | 命令 |
|---|---|
| 原有 JSON 场景 | `cargo run -p gensolid-viewer` |
| AutoMate 的 XT 示例 | `cargo build --locked --release -p gensolid-viewer --example xt_preview` |
| 桌面窗口 | `cargo run -p gensolid-viewer --features native --bin gensolid-viewer-native -- model.step` |

现有网页继续调用原来的程序和示例。桌面功能关闭时不编译窗口及 GPU 依赖。后续如需让其他前端独立启用导入或渲染，可在包内细分 feature。

## 2. 数据所有权与接口（规划）

| 对象 | 所有者 | 更新条件 |
|---|---|---|
| `StepDocument` 或 XT 模型及诊断 | 桌面文档工作线程 | 打开、替换或关闭文档 |
| `Prototype` | 场景 | 一个文档内的一个几何定义，共享局部包围盒和网格键 |
| `Occurrence` | 场景 | 每次放置独立记录变换、所属节点和实例状态 |
| `MeshChunk` | CPU 缓存 | 按原型、修订版本、显示参数、LOD 和分块生成 |
| `FramePlan` | 场景 | 相机、显隐、选中或资源驻留发生变化时更新 |
| GPU 缓冲、绘制管线、拾取纹理 | 渲染器 | 上传、淘汰、视口变化或设备重建 |

以下 Rust 接口为设计草图。类型的有效范围为当前文档版本，示例省略导入、构造器和部分字段。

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

`DrawBatch.instances` 指向本帧 `visible` 中的一段。不同分块和材质可以引用同一批实例。渲染器只读场景的实例表，按需更新自己的 GPU 副本。拾取返回稳定的 `OccurrenceId`，不把可见列表下标当作实例身份。

`MeshKey.revision` 在几何或网格生成参数变化时更新。移动、隐藏或选中实例只更新实例数据。磁盘缓存另外使用源文件内容标识、源几何项、导入选项、网格参数和格式版本作为持久键，避免跨进程复用临时 ID。

```rust
// 主要调用边界，Result 沿用 gensolid_core::Result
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

接口用于说明责任边界。首版可直接在具体类型上实现这些方法。装配树、相机和资源计划都能单独做 CPU 测试。

## 3. 从文件到首帧

### STEP 路径

1. 文档工作线程运行 [StepReader::new](../crates/gensolid-step/src/document.rs)，解析全文和展开装配。首版在转换后读取装配及元数据。后续可先发布轻量装配索引。
2. 按[装配定义](../crates/gensolid-step/src/assembly.rs)遍历 `occurrences`。原型键为文档版本和 `item`。每条放置单独分配稠密 ID，反查保留 `root + path + item` 和必要的同路径序号。按路径前缀建树，一个产品节点可以拥有多个几何项。产品名、产品号和 `BodyId` 都不能单独标识实例。
3. 首版对完整选择调用一次 `reader.transfer(&[])`，按 `item` 将 `doc.bodies` 中的局部体与实例关联，查找关系等价于 `doc.bodies.get(&occurrence.item)`。句柄只在所属 `doc.model` 内有效。当前 `transfer` 会复制装配并筛选，避免逐实例调用。任一选中项导入失败时保留诊断，禁止把部分结果标记为完整导入。
4. 当前每个原型只调用一次 [body_tessellate_with_edges](../crates/gensolid-mesh/src/trimmed.rs)，后续按需为每个细节层次（LOD）各调用一次。三角形和原始边线共用顶点。显示弦高通过内核的 `Tolerance` 接口构造。法线计算和锐边拆分在原型局部坐标中完成，保留源边含义。当前版本检查整数转换并按原型分页上传，单个原型超出索引或设备缓冲限制时返回错误。后续可将大原型分块。
5. `StepOccurrence.transform` 已经是累计到根的变换。顶点与位移已按导入选项统一单位。应用一次变换，避免再次乘父节点矩阵或重复换算单位。缺失单位时按毫米解释，后续应保留缺失单位的诊断。世界变换和包围盒保留双精度。上传时实例平移量先减去装配中心再转为单精度，后续可改用相机原点。

后续按原型延迟导入需要给 STEP 层增加按几何项批量取数的接口，避免每个批次重复展开或复制整棵树。磁盘预处理缓存可独立加速重复打开。

### XT 路径（规划）

沿用 [xt_preview](../crates/gensolid-viewer/examples/xt_preview.rs) 的校验与显示回退语义。两端共用 [read_display_mesh](../crates/gensolid-viewer/src/xt_mesh.rs)。需要同时供示例和桌面使用的质量检查逻辑放入默认编译的 `xt_mesh` 模块，输入为顶点和索引切片。原示例保留 JSON 编解码。桌面端在 `import::xt` 中优先使用已检查体的网格，按需尝试按面显示或线框。保留缺面、未配对边、缺边和导入诊断。

实体检查状态与显示覆盖分别记录。只有实际通过检查的体才具备对应的精确操作能力。缺少可靠装配关系的 XT 只展示已知层级，合并显示网格只能按其可识别的粒度选择。

## 4. 大装配帧循环、内存与选择（规划）

```text
后台工作线程 → 有界结果队列 → 更新装配索引、诊断与 CPU 网格缓存
CPU 网格缓存 → 分帧上传和淘汰 → 更新 GPU 驻留表

窗口事件 → 相机和显隐 → 视锥剔除 → LOD 选择 + GPU 驻留表 → FramePlan
                                                       ├─ 可绘制批次 → 实体、边线、按需拾取
                                                       └─ 缺失资源 → CPU 缓存查询
                                                                     ├─ 命中 → 排队上传
                                                                     └─ 缺失 → 后台任务队列
```

- **生命周期**。主线程管理窗口、UI、场景和 GPU 提交。文档工作线程拥有精确模型。只传递拥有独立数据的消息。换文件时递增 `document_epoch`，取消旧任务并丢弃过期上传和拾取结果。当前前台窗口连续重绘以统计帧率。后续可在空闲时按事件重绘。
- **常驻预算**。分别限制 CPU 网格、待上传字节、GPU 几何页和单帧上传量。按字节对任务队列施加背压。优先保留可见和选中的资源，优先淘汰不可见的高精度页。在途 GPU 页等提交完成后回收。超预算时保留低精度表示或明确标记缺失。
- **绘制成本**。在现有实例化绘制上增加 CPU BVH。相机移动时按屏幕误差选取 LOD，交互期间允许关闭远处边线。重复件减少几何副本。大量独立件继续依靠分块、剔除和批处理。仅在基准确认提交或剔除成为瓶颈后引入 GPU 剔除与间接绘制。
- **拾取**。当前在点击时用 CPU 筛选包围盒并测试显示三角形。后续可按需绘制整数实例 ID 并异步读回，保留文档版本、帧号和请求序号，过滤过期响应。面和边拾取需要在网格生成时额外保存图元到源拓扑的映射。现有两种网格没有完整映射，禁止从简化网格猜测拓扑。
- **错误**。模型和资源操作返回带 `ErrorCode` 的错误。设备丢失后重建 GPU 资源，并按驻留优先级重新上传。精确能力缺失时返回明确诊断。内核拓扑判断沿用项目的谓词和精度规则。

## 5. 实施顺序与验收

| 阶段 | 可交付结果 | 核查重点 |
|---|---|---|
| 1. 最小桌面程序 | 原生窗口打开一个 STEP 文件，实体、边线、旋转、缩放、适合窗口 | 同一原型放置两次，局部网格只生成和上传一次，两处位置与单位正确 |
| 2. 装配交互 | 虚拟化树、实例拾取、隐藏、隔离、属性与诊断 | 隐藏一颗螺丝不影响同原型的其他螺丝，切换文档后旧结果失效 |
| 3. 数据覆盖 | XT 校验和显示回退，磁盘缓存、可取消作业、分帧上传 | 与原 XT 示例比较覆盖和诊断，网格预览不改变实体检查结论 |
| 4. 大装配 | BVH、LOD、驻留预算、压测工具 | 记录首帧、峰值工作集、显存、绘制批次、每帧三角形、帧间隔及拾取 P95 |

10 万实例基准至少覆盖共享一个原型、共享一万种原型、十万个不同原型三组。固定相机路径，分别测全景、局部和剖开后内部暴露的视角，区分冷启动和已有缓存、实体和带边线。合成数据只验证对应环节，最终验收需要实际工业装配及目标显卡。

构建遵循工作区 Rust 1.88、2024 edition 和 lint 设置，实施时核对新增依赖的版本兼容性与许可。场景测试可在无 GPU 环境运行，离屏渲染与目标硬件性能测试独立记录。除了工作区已有检查，分别验证默认配置和桌面配置。

```sh
cargo test --locked -p gensolid-viewer --all-targets
cargo test --locked -p gensolid-viewer --features native --all-targets
cargo clippy --locked -p gensolid-viewer --features native --all-targets -- -D warnings
cargo test --locked -p gensolid-viewer --features native --test offscreen -- --ignored --nocapture
```
