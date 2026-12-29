# Contributing to Gensolid

**English** | [简体中文](CONTRIBUTING.zh-CN.md)

We welcome contributions from people and AI agents. All contributions follow the rules in [`AGENTS.md`](AGENTS.md).

## Documentation languages

Write new documentation in English by default. For each new README, publish the English version as `README.md` and a Simplified Chinese version as `README.zh-CN.md` in the same directory. Update both versions together so the commands, examples and limitations stay in sync.

Place a language switcher directly below the title and link to the reader's language when a translation exists. See the [English](crates/gensolid-viewer/README.md) and [Chinese](crates/gensolid-viewer/README.zh-CN.md) Viewer guides. For translations of other documents, use the same suffix, as in `guide.md` and `guide.zh-CN.md`.

## Contribution requirements

- **Provenance.** Complete the code provenance declaration in the pull request template. State whether a person or an AI generated the code. For AI contributions, name the model and agent.
- **Sign-off.** Use `git commit -s` to add a `Signed-off-by` line. By signing off, you certify that you have the right to contribute the code under Apache-2.0, as described in the [Developer Certificate of Origin](https://developercertificate.org/).
- **Verifier changes.** Changes to `verifier/`, `gensolid-check` and the tolerance module require CODEOWNERS review. New test cases are especially valuable when they expose failures in the current kernel.
- **Design changes.** Before changing the data model, API or development process, add an architecture decision record (ADR) to [`docs/adr/`](docs/adr/).
