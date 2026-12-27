# 运行环境与内核身份

本 Skill 随 `gear-transmission-skills` 统一发布，不单独编号；核心算法来自原字节保留的 `packages/robot-joint-design/robot_joint`，齿面接触调用本库统一登记的 `packages/cylindrical-gear-ltca/gear_contact` 快照。

默认依赖仅需 `numpy`、`scipy`（绘图另需 `matplotlib`），无需 CAD 或有限元外部求解器。

## 安装与调用

1. **已克隆完整仓库**：在仓库根目录运行 `.\scripts\update-codex-skills.ps1 --pull`（Windows）或 `bash scripts/update-codex-skills.sh --pull`（macOS/Linux），脚本会配置 `.venv` 并同步全部三个 Skill。
2. **已安装发行包**：执行 `python -m pip install "gear-transmission-skills[plots]"` 后，可直接运行 `gear-robot-joint` 或 `python -m gear_transmission.robot_joint_cli`，也可以调用本 Skill 的 `scripts/run_robot_joint.py`（脚本会自动查找已登记的 `.gear-transmission-skills-install.json` 或仓库 `.venv`）。

运行时 `identity()` 会逐文件核对 `robot_joint_snapshot.json` 与 `kernel_snapshot.json` 的 SHA-256，源码或资源被改写时直接报错停止。
