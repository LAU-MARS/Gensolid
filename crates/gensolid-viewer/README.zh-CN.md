# Gensolid Viewer

[English](README.md) | **简体中文**

在原生窗口中打开 STEP 装配体，查看装配结构，选中单个零件，或单独查看重复零件中的某个实例。桌面版使用 winit 创建窗口，wgpu 绘制模型，egui 提供装配树和操作控件。

同一个 Cargo 包默认构建 `gensolid-viewer`，为 [Web 查看器](../../viewer/) 生成 JSON 场景。构建桌面版时需要启用 `native` 功能。

## 在 Windows 上运行

在仓库根目录打开 PowerShell，执行以下命令。不指定文件时，查看器会打开内置的[法兰轴承示例](examples/assembly.zh-CN.md)，包含 7 个原型和 39 个实例。

```powershell
cargo run --locked --release -p gensolid-viewer `
    --features native --bin gensolid-viewer-native
```

要打开自己的文件，可以把 `.step` 或 `.stp` 文件拖入窗口，点击「打开 STEP」或按 **Ctrl+O**。也可以在启动程序时传入文件路径。

```powershell
.\target\release\gensolid-viewer-native.exe `
    .\crates\gensolid-viewer\examples\assembly.step
```

## 视口操作

| 操作 | 方式 |
|---|---|
| 旋转 | 按住鼠标左键拖动。 |
| 平移 | 按住鼠标右键或中键拖动。 |
| 缩放 | 将指针移到要查看的位置，滚动滚轮。 |
| 适合窗口 | 双击视口或按 **F**。 |
| 选择实例 | 单击视口中的零件或装配树中的对应条目。按 **Esc** 取消选择。 |
| 隐藏或隔离 | 选中实例后按 **H** 隐藏，或点击装配树下方的「隔离」，只显示该实例。 |
| 恢复显示 | 点击装配树上方的「全部显示」。 |
| 切换视图 | 在工具栏选择「等轴测」「正视」「俯视」或「右视」，并切换「着色带边」「着色」或「线框」。 |

## 性能读数

窗口左下角显示当前图形后端和显卡型号。视口右上角显示两项实时数据。

- **FPS** 根据 wgpu 提交显示的帧间隔计算，约每半秒更新一次。垂直同步会将帧率限制在屏幕刷新率以内。窗口失去焦点时暂停连续绘制，重新获得焦点后重新计时。
- **整卡显存** 显示当前渲染显卡上所有程序合计已用的显存与总容量，单位为 MiB。在 Windows 和 Linux 上，后台线程每秒通过 NVIDIA 的 NVML 接口读取一次。驱动接口缺失、硬件不支持或多张同型号显卡无法区分时显示「不可用」。

## STEP 支持范围与限制

- [STEP 导入器](src/import/step.rs) 通过 [StepReader](../gensolid-step/src/document.rs) 读取 ASCII 或 UTF-8 文件，支持读取器能转换且能生成显示网格的实体和片体。长度统一换算为毫米，缺失单位时按毫米解释。只有直接指定给几何项的颜色才会应用于整个原型。
- 后台线程一次导入整个装配，保留源文档、装配路径与累计刚体变换。每个原型只生成一份局部网格，[渲染器](src/render/mod.rs) 按原型批量绘制可见实例。导入失败时，窗口会显示错误并保留原文档。
- 系统内存和显存都需要容纳完整场景，换文件时新旧场景会短暂共存。点选时，CPU 检查包围盒和显示三角形。显示网格只用于预览与交互。
- 10 万实例测试用同一个 STEP 方块生成阵列，验证绘制与显隐。该测试无法衡量工业装配的加载时间、内存占用或帧率。[架构与后续计划](../../docs/native-viewer-architecture.zh-CN.md) 介绍了后续的场景剔除、多层次细节（LOD）和分帧上传方案。

## 测试

在仓库根目录运行场景、STEP 导入与装配实例测试。

```powershell
cargo test --locked --release -p gensolid-viewer --features native `
    --lib --bins --test step_instances
```

有可用的 GPU 适配器时，可以运行离屏测试。测试会读取渲染结果的像素，校验实例位置、选中和显隐。

```powershell
cargo test --locked --release -p gensolid-viewer --features native `
    --test offscreen -- --ignored --nocapture
```

在关闭桌面功能的情况下检查默认 JSON 入口和场景库。

```powershell
cargo test --locked -p gensolid-viewer --no-default-features --lib --bins
```
