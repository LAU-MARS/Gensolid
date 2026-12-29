# 开放式法兰轴承

[English](assembly.md) | **简体中文**

启动 [Gensolid 原生查看器](../README.zh-CN.md)时不指定文件，即可打开此装配体。

[STEP 示例文件](assembly.step)是为查看器制作的原创测试模型，单位为毫米。安装法兰沿 X、Y 方向的尺寸均为 124 mm。装配体沿 Z 轴从螺栓末端的 −2 mm 延伸至内圈顶部的 30 mm。为便于观察滚动体，模型省略了保持架和螺纹。

根表示（#850）包含三个同心零件、十二颗直径 13 mm 的钢球和八组紧固件。钢球与紧固件分别分布在直径 55 mm 和 104 mm 的节圆上。每组紧固件（#760）复用同一套垫圈、螺杆和带倒角的六角头定义。相邻两组绕 Z 轴相差 45°。

在仓库根目录运行第一条命令，检查全部 7 个已通过校验的实体原型和 39 个实例。第二条命令只选择第二组紧固件，包含 3 个实例。

```sh
cargo run --locked -p gensolid-step --example step_reader -- crates/gensolid-viewer/examples/assembly.step
cargo run --locked -p gensolid-step --example step_reader -- crates/gensolid-viewer/examples/assembly.step 821
```
