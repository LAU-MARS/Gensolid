# AutoMate 原生 XT 零件库

从 [AutoMate v1](https://zenodo.org/records/7776208) 的 `parasolid.zip` 中按需读取单个 `.x_t`。索引、缩略图、三维视图和原文件下载都使用同一份 XT 数据。无须下载 STEP、安装 OCP 或调用外部 CAD 转换器。

## 启动与浏览

Windows 下双击 [start.cmd](start.cmd)，也可以在仓库根目录运行以下命令。

```sh
python tools/automate/serve.py --open
```

需要 Rust、Python 3.10+ 和 requests。首次启动构建 Rust 示例并读取约 88 MB 的 ZIP64 目录，分块可续传。服务仅监听 [127.0.0.1:8787](http://127.0.0.1:8787/)，用 Ctrl+C 关闭。端口占用时可加 `--port 8788`。

- “全部”含 451,967 件。编号按压缩包顺序从 1 开始，可搜索 `#122`、文件名或 ID 片段。点击“已缓存”查看本机保存过的原生预览。
- [原线框 441 件](http://127.0.0.1:8787/?group=wire441&page=1&id=14) 只显示首次审计中仅有线框的零件，搜索也限定在这组零件内。分组使用[原件编号与 CRC32](../../corpus/automate-smoke/wire-441.csv)，所有零件都走相同的解析流程。
- [大文件 14 件](http://127.0.0.1:8787/?group=large14&page=1&id=29522) 收录 2,219 件大文件回归中新增通过原生体检查的零件。两页共 14 件，按[编号和 CRC32](../../corpus/automate-smoke/large-14.csv) 核对原件，支持组内搜索。#220398 顶部仍有 72 段修剪边的相邻三角形法线接近相反，需进一步核对。
- 点击缩略图放大，左右方向键切换零件。拖动旋转，滚轮缩放，右键或 Shift 拖动平移。按 F 或双击适合窗口。
- “下载 XT”返回原始文件。读取时核对压缩包内的文件名、长度和 CRC32。展开解析信息可查看完整 schema、CRC32 和当前预览的限制。

## 解析和显示

`gensolid_xt::read_bytes` 按精确 schema 识别 AutoMate 的 `SCH_3200170_32001_13006` 和 ABC 的 `SCH_3001168_30100_13006`，只导入已支持的几何和拓扑。导入结果须通过 `check_body`。四个公开原件及校验摘要见 [AutoMate 回归样本](../../corpus/automate-smoke/README.md)。

- **XT 网格**来自已通过检查的体。Gensolid 对每个体调用 `body_tessellate`，并对实心体的三角形进行有向共边检查。
- **XT 显示网格**由 `gensolid_viewer::xt_mesh::read_display_mesh` 直接读取原件的面、裁剪环和有向边。相邻面共享同一组边界采样点。曲面在参数域内保留内孔并作约束三角剖分，细分点映射回三维。周期曲面可切开接缝或用环形参数域。锥顶和旋转轴上的顶点由相邻三角形共享。仅对已确认的平面允许局部投影插值。仅当所有面均有网格、三角形无重复和退化、每条有向边均有唯一反向配对时才发布此类型。
- **XT 混合预览**表示同一文件中只有部分体有网格。其余体尽量显示边线。
- **XT 线框**来自已导入的几何，或由 `gensolid_xt::read_wire_preview` 直接采样 XT 曲线、交线记录和面上的参数曲线。无边界的球面、环面可显示参数网格。实体处理超时后会用同一份 XT 数据尝试按面解析，仍无法生成完整网格时才尝试边线。

初次审计中有 1,181 件生成了网格，441 件只有线框。新版用同一批 1,622 个原始 XT 离线复测，原有网格全部保留。441 件均可从 XT 生成网格。单独对这 441 件执行按面解析，30,538 张源面全部覆盖，无边界插值。实体检查耗时受机器负载影响，两种网格的数量可能随超时变化。按面生成的网格仅供查看，不进入布尔运算等建模操作。API 的 `checked` 只表示体检查结果，`face_mesh` 独立记录按面解析的覆盖、插值和共边计数。

预览器按共边连接光滑区域，在锐边处分开计算着色法线。可以旋转查看[螺纹 #128](http://127.0.0.1:8787/?group=wire441&q=%23128&page=1&id=128)、[圆角 #171](http://127.0.0.1:8787/?group=wire441&q=%23171&page=1&id=171) 和[薄楔 #451966](http://127.0.0.1:8787/?group=wire441&q=%23451966&page=1&id=451966)。

界面分别显示网格类型和体检查结果。复杂相交曲面、部分样条及逐侧边界曲线仍可能无法完整导入，缺边和失败会提示。目录总量不代表已验证的预览数量。尺寸、网格、参数网和线框仅供显示，不用于建模或精度验收。此工具浏览单零件，未还原装配关系。

## 缓存

默认目录为仓库下的 `.automate-cache/7776208/`，也可通过 `AUTOMATE_CACHE` 指定。索引为 `catalog-xt.sqlite3`，按需请求的 512 KiB 原始压缩块保存在 `chunks/parasolid/`，成功生成的预览按版本、编号和原文件 CRC32 分开保存。旧版混合来源的预览不会被读取，已经下载的 XT 块可以复用。缓存不进入 Git，执行 `cargo clean` 后仍在。

每页只加载当前 12 个缩略图及所选模型，切换页面会取消待处理请求。已缓存的模型可离线重看。未缓存的零件需要网络，或将同版本完整 `parasolid.zip` 放到缓存目录。浏览时没有全库后台下载任务。

## 离线检查

如只需判断某个 XT 的实体是否通过内核检查，可直接运行以下命令。它不生成网格，也没有图库的渲染超时限制。

```sh
cargo run --locked --release -p gensolid-xt --example inspect_xt -- corpus/automate-smoke/168647.x_t
cargo test --locked -p gensolid-xt --test automate_checked
```

只有文件中的所有体都通过默认 `check_body`，且没有跳过几何检查，才计为 `Checked`。曲面交线需要从支撑曲面求得，并与 XT 给出的分支和方向吻合。边的两侧各有参数曲线时，导入器会保留两侧曲线，核对端点及整段误差。预览的 `kind` 只说明如何绘制，不能单独证明实体有效。图库的限时预览回退也可能让本可通过检查的文件显示为未确认。

`native-xt-v13` 按需重新生成预览和检查状态。原始 XT 缓存和旧版预览文件均保留。大小达到 1 MiB 的 XT 首次解析时限为 90 秒，较小文件仍为 20 秒。

对于没有共享三维曲线的双侧容差边，导入器会沿边的正方向匹配两侧参数，验证整个区间。若任一侧都不能单独充当公共边，可以用两条曲面轨迹在对应参数处的中点定义空间曲线。每一侧到公共边的距离都须在原始边公差内。无法确定交线分支或误差界时，预览不会标为已通过检查。

在仓库根目录执行以下命令。审计默认只读取缓存中已有完整数据块的 XT 原件，独立重跑解析和几何检查，逐件写入 JSONL，不读取预览缓存。出现解析失败或缺边时返回非零退出码。

```sh
python -m unittest discover -s tools/automate
node --test tools/automate/test_draw.mjs
cargo test --locked -p gensolid-xt -p gensolid-viewer -p gensolid-mesh -p gensolid-policy --all-targets
python tools/automate/audit.py --output target/automate/xt-audit.jsonl
python tools/automate/audit.py --wire441 --normal-cutoff=-0.9999 --output target/automate/normal-audit.jsonl
```

最后一条命令复现局部折叠筛查。它对相邻三角形的单位法线做点积，将低于指定余弦值的共边分为面内边（`interior_flags`）与原始 XT 边界（`trim_flags`）。面内告警会令审计失败。源边界可能是真实的锐边，单独计数。这个筛查不能排除全部自相交，也不代替实体检查。

`native-xt-v5` 有 18 件触发了 1,004 次面内告警，其中包括边界索引不一致引起的误报。`native-xt-v9` 用同一判据复测 441 件，面内告警为 0。原 18 件的 `worst_interior_dot` 均为正数，薄楔 #451966 的两段锐边保留在 `trim_flags` 中。

用 `python tools/automate/audit.py --wire441 --output target/automate/wire-441.jsonl` 复测这批原件，程序会校验编号与 CRC32，任一零件未生成完整网格即返回非零退出码。也可为 `audit.py` 添加 `--range 1 12` 检查指定范围。指定分组或范围时允许按需联网补齐 XT 数据块。若需显式缓存一个范围，可运行 `python tools/automate/serve.py --batch 1 12`，失败记录写入缓存目录的 `failures.jsonl`。范围均包含两个端点。

复测大文件分组时，以下命令要求 14 件都通过实体检查并生成完整网格。对于没有共享三维曲线、两侧参数曲线均无法直接采样的边，预览器会按原始 XT 节点编号查找导入器从两侧修剪曲线验证得到的空间轨迹。线框和按面预览可以独立使用这些轨迹，实体检查结果仍由 `check_body` 决定。

```sh
python tools/automate/audit.py --large14 --normal-cutoff=-0.9999 --output target/automate/large-14.jsonl
```

`xt_preview` 从标准输入读取一个 XT，向标准输出写 JSON。默认先尝试校验导入及细分，再按原始 XT 面生成显示网格。加 `--strict` 要求导入通过检查，`--faces` 单独测试按面生成网格，`--faces-or-wire` 允许按面失败时返回边线，`--wire` 单独检查原始曲线采样。
