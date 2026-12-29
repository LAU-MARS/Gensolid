# 参与贡献

[English](CONTRIBUTING.md) | **简体中文**

欢迎人类和 AI 代理贡献代码。所有贡献都遵守 [`AGENTS.md`](AGENTS.md) 中的规则。

## 文档语言

新文档默认用英文撰写。新增 README 时，在同一目录下提供英文版 `README.md` 和简体中文版 `README.zh-CN.md`。后续修改时同步更新两版，确保命令、示例和限制说明一致。

在标题正下方放置语言切换链接。引用已有译文的文档时，优先链接到当前语言版本。可以参考 Viewer 的[英文指南](crates/gensolid-viewer/README.md)和[中文指南](crates/gensolid-viewer/README.zh-CN.md)。其他文档提供译文时也沿用相同后缀，例如 `guide.md` 和 `guide.zh-CN.md`。

## 贡献要求

- 每个 PR 都要填写模板中的**代码来源声明**，注明代码由人工还是 AI 生成。使用 AI 时请注明模型与代理名称。
- 提交时使用 `git commit -s` 添加 `Signed-off-by`，表示你有权以 Apache-2.0 许可提交这些代码，详见[开发者来源证书（DCO）](https://developercertificate.org/)。
- `verifier/`、`gensolid-check` 和容差模块属于验证层，修改这些内容需要 **CODEOWNERS 审核**。我们尤其欢迎能揭示现有内核缺陷的测试用例。
- 修改数据模型、API 或开发流程前，请先在 [`docs/adr/`](docs/adr/) 新增一篇**架构决策记录（ADR）**。
