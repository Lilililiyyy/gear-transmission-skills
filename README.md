# Gear Transmission Skills

[中文](README.md) · [English](README_EN.md)

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776ab?logo=python&logoColor=white)](https://www.python.org/) [![License: AGPL-3.0-only](https://img.shields.io/badge/License-AGPL--3.0--only-blue.svg)](LICENSE) [![GitHub Release](https://img.shields.io/github/v/release/Lilililiyyy/gear-transmission-skills)](https://github.com/Lilililiyyy/gear-transmission-skills/releases)

用自然语言或命令行调用本地 Python 求解器，分析**圆柱齿轮的承载接触、自适应收敛与轴系变形**，校核**直齿、弧齿锥齿轮的几何、强度与接触**，以及完成**机器人关节单/双级 NGW 行星传动的需求选型与多工况校核**。每个案例都能保存输入、中英文图表、报告和原始数据，再从输入独立复算。

> **开源齿轮与机器人关节计算矩阵**：[Gear Transmission Skills（统一技能与复算入口）](https://github.com/Lilililiyyy/gear-transmission-skills) · [Cylindrical Gear LTCA](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA) · [Bevel Gear Design](https://github.com/Lilililiyyy/Bevel-Gear-Design) · [Robot Joint Design](https://github.com/Lilililiyyy/robot-joint-design)

[功能模块](#功能模块) · [可用技能](#可用技能) · [安装](#安装) · [工程案例](#使用) · [输出与验证](#输出与验证) · [文档与开发](#文档与开发) · [更新记录](#更新记录)

![28/56 直齿轮在 80 N·m、12 μm 失准下的整齿接触压力包络，从左至右为 0、8、12 μm 齿向鼓形](docs/readme/crown-80.png)

**齿向鼓形能同时降低峰压和传动误差吗？** 在上图的 80 N·m、12 μm 失准工况下，鼓形从 0 增至 8 μm，峰压从 **1,004.3 降至 878.5 MPa**，法向传动误差（TE）峰峰值却从 **2.900 增至 3.089 μm**。[查看三个载荷下的比较方法](#c01)

## 功能模块

| 设计任务 | 可获得的结果 | 运行示例 |
| --- | --- | --- |
| 圆柱齿轮承载接触分析（LTCA） | 齿面载荷分布、瞬时压力带、整齿压力包络、法向 TE 和啮合刚度 | [单工况](#单工况) · [18/77 斜齿](#c03) |
| 双轴自适应离散收敛与局部二分 | 自动推进条带数与相位数至末三级容差通过，输出收敛判定表与曲线 | [C06 自适应收敛](#c06) |
| 比较修形与失准 | 同一色标下的接触图、各载荷的峰压与 TE、给定候选中的非支配方案 | [C01 齿向鼓形](#c01) |
| 耦合阶梯轴与线性轴承 | 计入轴系柔度后的齿面载荷，以及逐相位节点位移、转角和轴承反力 | [C02 轴系响应](#c02) |
| 复算圆柱齿轮强度 | 用给定评级因子和材料限值复算 ISO 6336:2006 应力，与同工况参照值逐项比较 | [C03 完整案例](#c03) |
| 校核锥齿轮几何与强度 | 节锥与齿部尺寸、三向啮合力、接触及两轮齿根应力、安全系数 | [C04 弧齿强度](#c04) |
| 生成锥齿轮实体并检查无载接触（TCA） | 单轮与装配 STEP、单轮 BREP、首触位置和无载 TE | [C05 直齿装配](#c05) |
| 锥齿轮承载接触分析 | 节点有限元求解的齿对分载、受载 TE、从动轴切线扭转刚度及接触面片 | [C05 承载接触](#c05) |
| 机器人关节 NGW 需求选型与校核 | 从速比/包络/载荷自动筛出齿组，校核行星分载、内外啮合 LTCA、刚度、机电热与双级串联 | [C07 机器人关节](#c07) |

## 可用技能

<!-- skills:start -->

| Skill | 适用齿轮 | 内核版本 | 独立计算项目 |
| --- | --- | --- | --- |
| [cylindrical-gear-analysis](skills/cylindrical-gear-analysis/SKILL.md) | 直齿、斜齿圆柱齿轮，内啮合或外啮合 | 0.5.0 | [Cylindrical Gear LTCA](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA) |
| [bevel-gear-design](skills/bevel-gear-design/SKILL.md) | 零偏置相交轴直齿、弧齿锥齿轮 | 0.10.0 | [Bevel Gear Design](https://github.com/Lilililiyyy/Bevel-Gear-Design) |
| [robot-joint-design](skills/robot-joint-design/SKILL.md) | 机器人关节单/双级 NGW 直齿行星传动 | 0.8.2 | [Robot Joint Design](https://github.com/Lilililiyyy/robot-joint-design) |
<!-- skills:end -->

三套计算内核均随库提供，无需重复安装独立项目。默认安装支持 C01–C04、C06 及 C07 的计算与中英文绘图（`--lang zh|en`）。C05 的 CAD、TCA 和有限元计算需要[额外依赖](#c05)。当前锥齿轮入口不覆盖准双曲面齿轮；机器人关节入口面向零变位直齿 NGW 行星传动。

## 安装

### 通过智能体安装

在装有 Git 和 Python 3.10–3.12 的电脑上，把下面的请求发给可以执行本地命令的 Codex 或 Claude Code。

```text
请从 https://github.com/Lilililiyyy/gear-transmission-skills.git 安装全部三个 Skills。
将仓库克隆到固定目录，已有检出则复用。进入仓库后运行
bash scripts/update-codex-skills.sh --pull
Windows PowerShell 改用 .\scripts\update-codex-skills.ps1 --pull
再用同一入口运行 --check。保留仓库和 skills/ 下的完整技能目录。
用安装器返回的 Python 运行 single_case.json，带图并独立复算。
返回解释器路径、报告路径和 replay.json 中的 passed。
```

<details>
<summary>通过命令行安装或更新 Codex Skills</summary>

```bash
git clone https://github.com/Lilililiyyy/gear-transmission-skills.git
cd gear-transmission-skills
```

**Windows PowerShell**

```powershell
.\scripts\update-codex-skills.ps1 --pull
.\scripts\update-codex-skills.ps1 --check
```

**macOS、Linux 或 Git Bash**

```bash
bash scripts/update-codex-skills.sh --pull
bash scripts/update-codex-skills.sh --check
```

脚本创建项目 `.venv`，将完整技能同步到 `~/.agents/skills/`。后续在同一仓库重复对应的两条命令即可。`--pull` 要求工作区干净且可快进。`--check` 核对安装与内核文件，实际求解用下方示例。

</details>

**Claude Code、WorkBuddy 和 Cursor** 可在项目虚拟环境中运行 `python -m pip install -c constraints.txt -e ".[plots]"`，再按[安装指南](docs/installation.md#宿主注册)注册所需的完整 Skill 目录。Claude Code 使用 `~/.claude/skills/`，WorkBuddy 导入本地技能包并启用，Cursor 可用 Skills CLI 注册。

## 使用

### 单工况

在 Codex 中用 `$cylindrical-gear-analysis` 或 `$bevel-gear-design` 点名技能，在 Claude Code 中用 `/` 前缀。也可直接发送下面的任务。换成自己的齿轮副时，给出齿数、模数、齿宽、压力角、螺旋角及旋向、材料、扭矩与修形参数，注明单位。

> 使用 cylindrical-gear-analysis 运行随附的单工况示例。给出峰压和法向 TE 峰峰值，分别展示瞬时压力带与整齿压力包络。保存报告和原始数组，独立复算后告诉我是否通过。

命令行示例均在仓库根目录执行，`python` 指安装器返回的解释器或已激活的项目环境。每次运行和复算都要指定新目录。

```bash
python -m gear_transmission run skills/cylindrical-gear-analysis/assets/single_case.json --output output/single --plots
python -m gear_transmission replay output/single --output output/single-replay
```

[单工况输入](skills/cylindrical-gear-analysis/assets/single_case.json)含 8 μm 齿向鼓形和 6 μm 齿顶修缘。下方 C01 单独比较鼓形，两个案例的结果应分开看。

<a name="c01"></a>

### C01 · 28/56 直齿轮的齿向鼓形比较

> 使用 cylindrical-gear-analysis 运行 crown_study.json。比较 20、80、120 N·m 下的三个鼓形方案，指出哪个方案峰压最低、哪个方案传动误差波动最小。给出同色标接触图并复算。

[案例输入](skills/cylindrical-gear-analysis/assets/crown_study.json)固定全齿宽法向失准 12 μm，采用 32 个相位、21 条带。下表列出每个载荷下的 **条带中心峰压（MPa）／法向 TE 峰峰值（μm）**。

| 小轮齿向鼓形 | 20 N·m | 80 N·m | 120 N·m |
| ---: | ---: | ---: | ---: |
| 0 μm | 712.3 / 1.524 | 1,004.3 / 2.900 | 1,121.5 / 3.708 |
| 8 μm | 535.0 / 1.129 | 878.5 / 3.089 | 1,022.4 / 4.139 |
| 12 μm | 572.9 / 1.286 | 913.6 / 3.168 | 1,057.5 / 4.272 |

三个载荷下，8 μm 方案的峰压都最低。20 N·m 时它的 TE 波动也最小，80 和 120 N·m 时则是无鼓形方案的 TE 波动最小。首图显示一个轮齿通过啮合区时各点的最大压力，不能把整个着色区当作同一时刻的承载面积。

<details>
<summary>复现 9 次求解和首页接触图</summary>

```bash
python -m gear_transmission run skills/cylindrical-gear-analysis/assets/crown_study.json --output output/crown --plots
python -m gear_transmission replay output/crown --output output/crown-replay
```

逐工况数据见 `study.json`，首图见 `plots/point_002/07_contact_pass_comparison.png`。在给定候选中，按最坏工况峰压与 TE 峰峰值筛选，0 和 8 μm 均为非支配方案。

</details>

<a name="c02"></a>

### C02 · 28/56 斜齿轮的轴系响应

[轴系案例](skills/cylindrical-gear-analysis/assets/shaft_bearing_case.json)在 80 N·m 下考虑两根阶梯轴与线性轴承。16 个相位共导出 96 行节点响应。下表括号内依次为节点号、相位序号，均从 0 开始。

| 轴 | 位移峰值（μm） | 转角峰值（mrad） | 轴承反力峰值（N） |
| --- | ---: | ---: | ---: |
| 小轮轴 | 42.263（2，9） | 1.269（2，9） | 3,560.09（1，9） |
| 大轮轴 | 8.390（1，9） | 0.680（0，9） | 1,744.63（2，14） |

<details>
<summary>运行轴系案例并定位峰值</summary>

```bash
python -m gear_transmission run skills/cylindrical-gear-analysis/assets/shaft_bearing_case.json --output output/shaft
python -m gear_transmission replay output/shaft --output output/shaft-replay
```

按 `report.md` 的轴名、节点号和相位序号查 `cases/case_001/shaft_nodes.csv`。表中峰值为三分量向量的模，CSV 保留带符号的分量。无轴承节点的反力留空。

Skills 自 v0.7.0 起已包含 [Cylindrical-Gear-LTCA v0.4.0](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA/releases/tag/v0.4.0)。两边的轴系示例计算输入相同，Skills 仅在外层增加 `schema` 与 `case` 请求包装。

</details>

<a name="c03"></a>

### C03 · 18/77 斜齿轮的强度与接触对标

[完整案例](packages/cylindrical-gear-ltca/examples/helical_18_77_case.json)在 100% 载荷下复算了 12 项几何量和 14 项强度量，均在随附 MASTA 参照的容差内。主工况的法向 TE 峰峰值为 **0.0341 μm**。强度计算采用案例给定的评级因子和材料应力限。

| 同相位、同齿对的瞬时压力带 | 承载 TE、刚度、峰压及总法向载荷 |
| :---: | :---: |
| ![上为 MASTA 参照，下为本项目计算的瞬时接触压力](docs/readme/helical-band.png) | ![参照与计算曲线叠加，同一稳态周期原样重复三次](docs/readme/helical-cycle.png) |

左图固定一个相位和一对轮齿，沿接触线的长度用 mm，垂直方向的半宽用 μm。右图将同一稳态周期重复显示三次。两图均可点击查看原图。

<details>
<summary>复现主工况、三个敏感性方案与对标图</summary>

```bash
python -m gear_transmission case --output output/helical --plots
python -m gear_transmission replay output/helical --output output/helical-replay
```

查看 `workflow_summary.json`、`strength.json`、`ltca/` 和 `sensitivity/`。[完整工作流说明](skills/cylindrical-gear-analysis/references/new-workflow.md)列出了各图的数据定义。自定义工况使用 `run`，随附参照只适用于对应案例。

</details>

<a name="c04"></a>

### C04 · 17/47 弧齿锥齿轮的啮合力与名义强度

> 使用 bevel-gear-design 计算随附的 17/47 弧齿锥齿轮案例，给出三向啮合力和接触、齿根安全系数。分别说明设计目标是否达到、参照数据是否匹配，再独立复算。

[案例](skills/bevel-gear-design/assets/spiral_17_47_case.json)的小轮扭矩幅值为 64 N·m，转速为 1,500 r/min。小轮切向力为 **2,214.53 N**。接触、小轮齿根、大轮齿根的安全系数分别为 **1.976、2.418、2.060**，均达到本例给定下限。名义几何与强度的 [129 项参照数据](skills/bevel-gear-design/assets/spiral_17_47_reference.json)全部在容差内。

| 节锥、尺寸与两轮啮合力 | 应力对比、相对差及安全系数 |
| :---: | :---: |
| ![节锥、关键尺寸和切向、径向、轴向啮合力](docs/readme/spiral-forces.png) | ![与 MASTA 参照的应力差以及各安全系数和目标下限](docs/readme/spiral-strength.png) |

<details>
<summary>校验输入、计算名义强度并复算</summary>

```bash
python -m gear_transmission.bevel_cli check skills/bevel-gear-design/assets/spiral_17_47_case.json
python -m gear_transmission.bevel_cli run skills/bevel-gear-design/assets/spiral_17_47_case.json --output output/spiral --plots --reference skills/bevel-gear-design/assets/spiral_17_47_reference.json
python -m gear_transmission.bevel_cli replay output/spiral --output output/spiral-replay
```

默认计算到 `strength`。复制案例时保留两份制造文件与 `request_file` 的相对路径。更改工况后移除 `--reference` 及其路径。未提供参照时，`reference_comparison` 为 `null`。

</details>

<a name="c05"></a>

### C05 · 16/32 直齿锥齿轮的三维装配与承载接触

[直齿案例](skills/bevel-gear-design/assets/straight_16_32_case.json)的小轮扭矩为 40 N·m。从 −11.25° 到 +11.25°，节点有限元在 **9 个采样位置**均达到求解器的收敛条件。从动轴切线扭转刚度为 **265.2–368.3 kN·m/rad**。模型固定两轮孔壁，不包含 C02 的轴与轴承柔度。局部峰压和周期响应仍需验证网格与相位收敛性。

| 轮坯、工作面与齿根连接 | 无载首触与传动误差 |
| :---: | :---: |
| ![16/32 直齿锥齿轮装配、球面渐开线工作面与工程齿根连接](docs/readme/straight-geometry.png) | ![无载相切分支、首触包络及相切位置](docs/readme/straight-tca.png) |

<details>
<summary>安装可选依赖并分阶段运行</summary>

```bash
python -m pip install -e ".[bevel-contact,plots]"
python -m gear_transmission.bevel_cli run skills/bevel-gear-design/assets/straight_16_32_case.json --through tca --plots --output output/straight-tca
python -m gear_transmission.bevel_cli run skills/bevel-gear-design/assets/straight_16_32_case.json --through ltca --output output/straight
python -m gear_transmission.bevel_cli replay output/straight --output output/straight-replay
```

第一条计算命令生成上图与装配文件 `output/straight-tca/calculation/cad/pair.step`。只需实体时可改用 `--through cad`。第二条计算命令从原输入独立运行至 LTCA，逐相位结果见 `output/straight/calculation/workflow.json` 中的 `ltca.results`。

</details>

> [!IMPORTANT]
> v0.8.0 在此 9 相位案例上启用 `--through ltca --plots` 或 `--contact-diagnostics` 时，可能因总 TE 与分量之和的校验失败而中止绘图。上例将无载绘图与承载求解分开。图中显示的是无载相切位置，承载结果请读数值文件。

<a name="c06"></a>

### C06 · 圆柱齿轮双轴自适应离散收敛检查

接入 [Cylindrical Gear LTCA 0.5.0](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA) 后，可直接对单工况同时扫描接触线条带数与每周期相位数，并按相对容差加绝对容差判定末三级相邻变化。对[单工况示例](skills/cylindrical-gear-analysis/assets/single_case.json)采用 `space_levels=[11, 21, 41, 81]`、`phase_levels=[8, 16, 32, 64]` 与 `2%` 相对容差，求解器在第一轮（共 5 组唯一配置）即在 **41 条带 × 32 相位**通过检查（条带方向最大比值 `0.3279`，相位方向 `0.7008`）：中心峰压 **878.43 MPa**，法向 TE 峰峰值 **2.952 μm**，平均法向刚度 **508.96 N/μm**，且 `replay` 复算通过。

![28/56 直齿轮双轴自适应条带与相位收敛曲线](docs/readme/adaptive-convergence.png)

<details>
<summary>运行自适应收敛检查并复算（支持 --lang en 输出英文图）</summary>

```bash
python -m gear_transmission adaptive skills/cylindrical-gear-analysis/assets/single_case.json --output output/adaptive --plots
python -m gear_transmission replay output/adaptive --output output/adaptive-replay
```

查看 `adaptive/report.md`、`adaptive/study.json` 和 `plots/08_adaptive_convergence.png`。如需英文图，在命令末尾加 `--lang en`。

</details>

<a name="c07"></a>

### C07 · 机器人关节 NGW 需求选型与多工况校核

新增 `robot-joint-design` 技能，集成 [Robot Joint Design 0.8.2](https://github.com/Lilililiyyy/robot-joint-design)（共用本库已登记的 `gear_contact 0.5.0` 内核），支持单级 NGW 校核、从需求自动选型及双级串联初算，默认依赖即可运行。

- **需求自动选型（MN8014 7.2:1、峰值 18 N·m、φ112×73 mm 包络）**：在 [mn8014_design_requirements.json](skills/robot-joint-design/assets/mn8014_design_requirements.json) 中枚举 **288** 个候选，按排序完整校核 **7** 个（前 6 个均超出 60 MPa 峰压上限），入选 **`g0146`（25/65/155 齿、3 行星、模数 0.5 mm、齿宽 16 mm）**：外径 **96.75 mm**、轴向 **63.5 mm**、毛坯质量 **79.86 g**、峰压 **57.88 MPa**、最小输出扭转刚度 **428.40 N·m/rad**。独立复算检查全部 24 组接触数组并全部通过。
- **34 工况全校核（DFKI 6:1 摆台）**：[dfki_pendulum_case.json](skills/robot-joint-design/assets/dfki_pendulum_case.json)（20/40/100 齿、3 行星、模数 0.5 mm、齿宽 5 mm）全部 34 个工况收敛且 14 项已配置判据通过：最大行星均载系数 **1.844**、最大接触峰压 **827.2 MPa**（太阳轮–行星轮）/ **334.5 MPa**（行星轮–内齿圈）、最小输出刚度 **23,432 N·m/rad**、确定性角度预算 **5.99 arcmin**、电机/减速器最高周期稳态温度 **28.94 / 27.64 °C**。独立复算核对全部 **204** 组接触数组通过。

| MN8014 288 候选筛选与权衡 | DFKI 6:1 关节峰值工况四齿面接触压力 |
| :---: | :---: |
| ![MN8014 需求选型候选峰压、质量与输出刚度权衡](docs/readme/robot-joint-design.png) | ![DFKI 6:1 关节峰值工况太阳轮、行星轮与内齿圈通过程压力图](docs/readme/robot-joint-contact.png) |

<details>
<summary>运行需求选型、DFKI 全校核、双级串联及独立复算</summary>

```bash
# 1) 需求选型（288 候选枚举 + 完整校核 + 独立复算）
gear-robot-joint run skills/robot-joint-design/assets/mn8014_design_requirements.json --output output/mn8014 --plots
gear-robot-joint replay output/mn8014 --output output/mn8014-replay

# 2) DFKI 6:1 摆台 34 工况全校核 + 204 组接触数组复算（完整求解耗时约数分钟）
gear-robot-joint run skills/robot-joint-design/assets/dfki_pendulum_case.json --output output/dfki --plots
gear-robot-joint replay output/dfki --output output/dfki-replay

# 3) 双级 NGW 串联初算（20:1 总速比）+ 复算
gear-robot-joint run skills/robot-joint-design/assets/two_stage_ngw.json --output output/two-stage
gear-robot-joint replay output/two-stage --output output/two-stage-replay
```

加 `--lang en` 可直接输出英文论文风格图表（`PNG/SVG/PDF`）。

</details>

## 输出与验证

| 要确认的内容 | 查看位置 |
| --- | --- |
| 计算是否完成、使用了哪些输入 | 原结果目录的 `run.json` 和 `report.md`。先确认 `status=completed` |
| 圆柱齿轮的载荷和压力从哪里来 | 常规工况的 `cases/case_NNN/arrays.npz` 和 `diagnostics.json`。只重绘时用 `python -m gear_transmission plot output/single --output output/redraw` |
| 锥齿轮达到哪个阶段、强度是否达标 | `calculation/workflow.json` 中的 `completed_stages` 与 `strength_assessment`。标准接触应力与 LTCA 局部压力要分开解读 |
| 能否从原输入重现结果 | 复算目录的 `replay.json`。检查 `passed` 和差异记录 |

> [!NOTE]
> `replay` 会检查原文件、代码和数值环境，再从输入重新求解。通过代表本次结果在该环境下可复现。网格收敛、实物试验与寿命评估需要各自的验证依据。

## 文档与开发

| 用途 | 文档 |
| --- | --- |
| 安装与维护 | [安装指南](docs/installation.md) · [开发说明](docs/development.md) · [参与贡献](CONTRIBUTING.md) · [引用信息](CITATION.cff) · [v0.9.0 验收记录](evaluations/skill-update-0.9.0.json) |
| 圆柱齿轮 | [输入与单位](skills/cylindrical-gear-analysis/references/input-contract.md) · [结果定义](skills/cylindrical-gear-analysis/references/results.md) · [图表与完整案例](skills/cylindrical-gear-analysis/references/new-workflow.md) |
| 锥齿轮 | [输入与阶段](skills/bevel-gear-design/references/input-contract.md) · [运行环境](skills/bevel-gear-design/references/runtime.md) · [结果与限制](skills/bevel-gear-design/references/results.md) · [来源映射](docs/bevel-source-map.json) |
| 机器人关节 | [输入与模式](skills/robot-joint-design/references/input-contract.md) · [运行环境](skills/robot-joint-design/references/runtime.md) · [结果与边界](skills/robot-joint-design/references/results.md) · [来源映射](docs/robot-joint-source-map.json) |

## 许可与商业授权

本项目采用 [AGPL-3.0-only](LICENSE)。如需闭源集成或定制扩展，详见 [商业授权说明](COMMERCIAL.md) 或[联系作者](https://github.com/Lilililiyyy)。

## 更新记录

- **2026-12-27 · v0.9.0**
  - 新增第三个核心技能 `robot-joint-design`，集成 [Robot Joint Design 0.8.2](https://github.com/Lilililiyyy/robot-joint-design)（提交 `e996078`，共用本库已登记的 `gear_contact 0.5.0` 快照），提供 `gear-robot-joint` 命令及单级 NGW 校核、需求驱动选型、双级串联初算与全接触数组独立复算。
  - 同步圆柱齿轮内核至 `0.5.0`（提交 `9f7c9d6`），新增 `gear-design adaptive` 双轴自适应离散收敛检查与收敛曲线图、支持 `case.refine_boundaries` 局部条带二分及强偏载牛顿方向修正。
  - 三套技能全面支持 `--lang zh|en` 双语出图（英文图零中文残留）；升级 `scripts/run_*.py` 入口自动发现已登记解释器或仓库 `.venv`，新增 `.claude-plugin/plugin.json`、`CITATION.cff`、`COMMERCIAL.md`、`CONTRIBUTING.md`，并放开 Python 3.12 支持。

- **2026-12-12 · v0.8.0**
  - 修正轴承刚度换算。曾使用 `stiffness_n_per_mm` 或 `stiffness_n_per_um` 的工况请用原请求重新计算。直接输入 N/m 的工况不受此问题影响。
  - 逐段记录轴材料默认值，导出轴系节点 CSV，在报告中定位峰值。完整案例带图复算保留原工况集合。
  - 锥齿轮内核仍为 0.10.0，快照更新至 `e476547`，包含轮坯、接触边界和压力显示修正。新增接触诊断图，修复直齿传动误差周期图，复算前核对完整文件清单。

- **2026-11-15 · v0.7.0**

  - 同步圆柱齿轮 LTCA 0.4.0。在常规 LTCA 请求中配置 `shaft_system`，可计算阶梯轴与线性轴承变形对齿面载荷分配的影响。
  - 保存逐相位轴承反力、轴节点位移和转角、条带法向位移，并在复算时逐项比较。[轴系耦合示例](skills/cylindrical-gear-analysis/assets/shaft_bearing_case.json)

- **2026-11-12 · v0.6.0**

  - 接入圆柱LTCA 0.3.0：保留固定版本响应回归、多工况收敛矩阵及原组件对标的独立状态。
  - 比较请求新增 `study.pressure_metric=center|endpoint`，默认中心压力；所选指标贯穿约束、Pareto、报告、方案比较图、独立复算和只读重绘。
  - 端点指标缺少实际数据时明确拒绝，原中心／端点数组和单位保持不变；快照按来源提交、逐文件哈希和函数行段登记。
  - 快照直接读取固定 Git 提交字节，避免检出换行影响来源哈希。[本地验收](evaluations/ltca-first-round-0.6.0.json)：103项内核测试、50项适配测试及10案响应回归通过；三类工况仍存在离散敏感性，保留未收敛状态。

- **2026-11-12 · v0.5.1**

  - 修复发布校验与README展示格式不一致的问题：保留Release徽章和四列技能表，不再要求已删除的库版本说明区块及状态列。
  - 内核版本继续从快照同步；固定提交与文件哈希保留在快照清单，发布说明继续列出内核提交。
  - 增加四列表格、只读检查及重复同步回归检查；计算内核和历史发布记录不变。

- **2026-11-02 · v0.5.0**

  - 全库统一发布版本，取消单个 Skill 的独立编号；版本只在根 `pyproject.toml` 维护，运行时读取发行版元数据。
  - 中英文技能表格展示实际集成的内核版本与固定提交，从现有快照清单自动同步；内核继续独立发布和验证。
  - 增加版本一致性检查与发布工具；主分支提交通过全部 CI 后自动创建版本标签和中英文 GitHub Release，历史标签及验收记录保留。

- **2026-11-02 · v0.4.1**

  - 修正圆柱接触图把完整渐开线范围误作实际啮合范围的问题；中心条带的显示支撑仅延拓到其自身积分边界，原压力与 PPTE 不变。
  - 单图、源项目案例与多方案比较共用源工程 `contact_display`，统一色带、等压线与坐标；标准流程自动生成统一色标的接触比较图。
  - 新增 `plot`：先校验保存结果，再只读原数组重绘；明确区分重绘与重新求解／复算。修复验收见 [0.4.1 记录](evaluations/contact-display-0.4.1.json)。

- **2026-11-02 · v0.4.0**

  - 新增 `bevel-gear-design`，接入0.10.0锥齿轮重建内核、两组原生案例和制造输入，保留逐文件哈希与函数行段来源。
  - 新增 `gear-bevel` 及校验、分阶段计算、绘图、同工况参照比较与实际独立复算；安装器同步两个完整Skill。
  - 直齿／弧齿几何强度、来源及文件篡改检查纳入自动验收。CAD、TCA、LTCA及不同高级接触路线的端到端状态分别记录，不由强度案例通过推断。

- **2026-11-02 · v0.3.0**

  - 补齐独立项目的案例编排、绘图后处理及公开对标输入，完整登记 47 个来源文件并在运行时校验。
  - 新增 `case` 完整案例入口，直接调用原项目新版工作流，支持显式因子强度、同相位接触对标、整齿压力和敏感性分析。
  - 普通工况接入新版绘图，区分中心压力、独立端点压力、瞬时压力带与通过程包络；保留三周期原样展开及 SI 复绘数据。
  - 增加全资源同步／校验脚本、全数组及强度复算、图表来源对比和 wheel 分发验收。

- **2026-11-01 · v0.2.0**

  - 集成独立圆柱齿轮项目 `0.2.0`，按提交 `c63030d` 的干净工作树更新 21 个文件、来源哈希和函数映射。
  - 同步 ISO 未承载接触点的曲率处理与延伸接触 CSV 标记导出，并补充对应回归检查。
  - 统一库、Skill 和内核版本，修正 Skill 入口的许可标记及复算中相同无穷值的差值诊断；重新验证安装、来源一致性与独立复算。

- **2026-10-30 · v0.1.0**

  - 首个可运行技能 `cylindrical-gear-analysis`：保留圆柱齿轮 LTCA 内核，支持单工况、修形方案比较、报告、图表与独立复算。
  - 增加跨平台 Codex 安装入口：`--pull` 更新并安装，`--check` 校验完整资源与运行环境，保护已有同名技能和本地修改。
  - 提供中英双语 README、安装与开发说明；详细计算模型链接至独立项目。
  - 首次发布至 GitHub，通过 Windows／Linux 与 Python 3.10／3.11 的四项 CI 验收。
