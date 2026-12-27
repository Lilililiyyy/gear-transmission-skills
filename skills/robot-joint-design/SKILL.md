---
name: robot-joint-design
description: 调用独立保留内核完成机器人关节（单级与双级 NGW 行星传动）需求选型、行星分载、内外啮合 LTCA 齿面接触压力、输出刚度、机电热与母线初筛及独立复算。适用：robot joint actuator design, planetary NGW gearbox sizing, load sharing, tooth contact analysis, backlash/stiffness & thermal screening. 不适用于谐波、摆线、斜齿或已标定样机的实测替代。
license: AGPL-3.0-only
---

# 机器人关节（NGW 行星传动）设计与校核

使用本库按原字节保留的 `robot_joint` 计算内核及共用 `gear_contact` 接触快照完成计算。`gear_transmission.robot_joint_workflow` 负责校验、调用、双语绘图、文件清单和独立复算，不在适配层重写计算公式；所有数值结论必须来自实际运行，不得凭记忆或示例拼造。

## 选择模式与输入

先读 [输入与模式契约](references/input-contract.md)。按任务选择三种模式（命令默认 `--mode auto` 自动识别）：

1. **单级关节校核（`analyze`）**：已有齿数、模数、齿宽、载荷谱（`duty_segments`）、支承、电机与热参数时使用。输出行星分载、太阳轮–行星轮及行星轮–内齿圈承载接触（LTCA）、输出扭转刚度、确定性角度预算、温升与各约束裕量。
2. **从需求自动选型（`design`）**：给定目标速比、包络尺寸（`package`）、载荷谱与必验约束（`required_checks`）时使用。枚举零变位直齿 NGW 候选、筛选几何/装配条件、完整校核可行候选并导出 `candidates.csv` 与 `selected_input.json`。
3. **双级 NGW 串联初算（`two-stage`）**：给定两级 `PlanetaryStage`（或随附双级配置）及正向功流输入扭矩、可选转速与效率，计算总速比、逐级切向力与转速映射。

所有公开输入统一使用 SI 单位（m、rad、N、N·m、Pa、rad/s、K、s）。缺失关键设计边界、载荷谱、热参数或许用限值时只追问缺失项，不擅自借用示例限值当作用户产品的真实许用值。

## 执行

环境问题读 [运行环境](references/runtime.md)。执行本 Skill 的 `scripts/run_robot_joint.py`（使用绝对路径，输出目录必须尚不存在）：

```text
python <本Skill绝对目录>/scripts/run_robot_joint.py check <输入.json>
python <本Skill绝对目录>/scripts/run_robot_joint.py run <输入.json> --output <新结果目录> --plots --lang zh
python <本Skill绝对目录>/scripts/run_robot_joint.py replay <原结果目录> --output <新复算目录>
```

需要英文图表时传 `--lang en`。随附公开演示案例位于 `assets/`：
- `assets/dfki_pendulum_case.json`：DFKI 摆台 6:1 单级 NGW 34 工况全校核（`analyze`）；
- `assets/mn8014_design_requirements.json`：MN8014 7.2:1、18 N·m、φ112×73 mm 需求选型（`design`）；
- `assets/two_stage_ngw.json`：双级 NGW 串联速比与切向力初算（`two-stage`）。

只在用户要求示例或输入一致时直接运行随附案例。命令非零退出或 `run.json.status != completed` 时报告真实失败阶段，不把部分输出写成成功。可复算交付必须实际执行 `replay` 并检查 `replay.json.passed`。

## 交付与边界解释

读 [结果定义与限制](references/results.md)，查看 `run.json`、`report.md` 及 `calculation/` 或 `design/` 下的原始数据。向用户返回主要指标、是否满足已配置约束、输入/报告/图表路径及 `replay.json.passed`。

明确区分：程序运行完成、已配置判据初筛通过、同环境数值复现、离散收敛、厂商总成对标与实物样机试验。当前模型基于固定内齿圈、零变位直齿、小变形线弹性与准静态协调假设；`configured_checks_pass=true` 仅代表本次已配置限值通过，未配置项不计入通过。谐波、摆线、斜齿、动力学冲击、润滑温升细化或样机认证超出当前范围时须明确说明。
