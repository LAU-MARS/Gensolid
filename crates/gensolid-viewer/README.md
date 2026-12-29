# Gensolid Viewer

同一个 Cargo 包提供两个入口。默认的 `gensolid-viewer` 继续为 [Web 查看器](../../viewer/) 提供 JSON 场景。`native` 功能增加独立的桌面程序，使用 winit 创建原生窗口，wgpu 绘制模型，egui 提供装配树和工具栏。窗口左下角显示实际图形后端和设备。

## 在 Windows 上运行

在仓库根目录执行下面的命令。无参数时打开内置的[法兰轴承装配](examples/assembly.md)，含 7 个原型和 39 个实例。

```powershell
cargo run --locked --release -p gensolid-viewer --features native --bin gensolid-viewer-native
```

构建后可直接运行程序并指定文件。

```powershell
.\target\release\gensolid-viewer-native.exe .\crates\gensolid-viewer\examples\assembly.step
```

| 操作 | 方式 |
|---|---|
| 打开 STEP | 拖入 `.step` / `.stp`，点击「打开 STEP」或按 Ctrl+O |
| 旋转、平移、缩放 | 左键拖动、右键或中键拖动、滚轮 |
| 适合窗口 | 双击视口或按 F |
| 选择或取消 | 单击视口中的零件或装配树条目，按 Esc 取消 |
| 隐藏、隔离、恢复 | 选择后按 H 隐藏，或使用树下方的「隔离」和树上方的「全部显示」 |
| 切换视图 | 工具栏选择等轴测、正视、俯视或右视，切换着色带边、着色或线框 |

## 视口右上角的性能读数

- **FPS** 按 wgpu 提交显示的帧间隔计算，每半秒左右更新一次。前台窗口按垂直同步节奏持续重绘，读数会受屏幕刷新率限制。窗口失去焦点后暂停连续绘制，重新获得焦点时重新计时。
- **整卡显存** 显示当前渲染 GPU 上所有程序合计已用的显存与总量，按 MiB 取整。后台线程每秒通过 NVIDIA 驱动的 NVML 读取一次。支持 Windows 和 Linux 上可唯一匹配的 NVIDIA 显卡。驱动接口缺失、硬件不支持或多张同型号卡无法区分时显示「不可用」。

## 当前能力和边界

- [STEP 导入](src/import/step.rs) 使用工作区的 [StepReader](../gensolid-step/src/document.rs) 读取 UTF-8 或 ASCII 文本，支持其能转换且能生成显示网格的实体和片体。长度统一为毫米，缺失单位时按毫米解释。暂只显示直接附在几何项上的整体颜色。
- 后台线程一次导入整个装配，保留源文档、装配路径与累计刚体变换。每个原型只生成一份局部网格，[渲染器](src/render/mod.rs) 按原型批量绘制可见实例。导入错误显示在窗口中，原文档保留。
- 当前需要完整的 CPU 和 GPU 驻留空间，换文件时新旧场景会短暂共存。点击选择用 CPU 检查包围盒和显示三角形。显示网格只供预览与交互。
- [架构与后续计划](../../docs/native-viewer-architecture.md) 包括大装配剔除、LOD 和分帧上传。现有 10 万实例测试使用同一个 STEP 方块生成阵列，仅验证绘制与显隐，不能据此估算工业装配的加载时间、内存或帧率。

## 验证

第一条覆盖场景、STEP 转换与装配实例。第二条需要可用的 GPU 适配器，会读取实际像素并校验实例位置、选中和显隐。第三条检查默认 JSON 入口与场景库。

```powershell
cargo test --locked --release -p gensolid-viewer --features native --lib --bins --test step_instances
cargo test --locked --release -p gensolid-viewer --features native --test offscreen -- --ignored --nocapture
cargo test --locked -p gensolid-viewer --no-default-features --lib --bins
```
