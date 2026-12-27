# Contributing / 参与贡献

欢迎通过 Issue、PR 或 Discussions 参与 `gear-transmission-skills` 的建设。

## 贡献方向 / Ways to Contribute

1. **Public benchmark cases / 公开对标案例**：提交公开可复现的齿轮副或机器人关节参数，对照第三方商业软件（如 MASTA、KISSsoft、Romax）或台架试验数据。
2. **Numerical discrepancies / 数值差异与边界问题**：附上完整输入 JSON、`run.json` 环境信息和预期差异说明。
3. **Host integrations & docs / 多宿主适配与双语文档**：完善 Codex、Claude Code、Cursor 或其他 Agent 宿主的接入说明与示例。

## 开发约定 / Development Rules

- **核心公式在独立内核仓库维护**：本库 `packages/` 下保留原字节快照，不在适配层 `src/gear_transmission/` 中重写接触、强度或分载公式。
- **所有数值必须实际计算并可复算**：新增案例或报告中的指标必须来自实际运行，并通过 `replay` 校验。
- **提交前本地检查**：

```bash
python -B scripts/release.py --check
python -B -m unittest discover -s tests -v
python -B scripts/check_wheel.py
```

## 许可协议 / License

提交至本仓库的代码与文档默认采用 [AGPL-3.0-only](LICENSE)。
