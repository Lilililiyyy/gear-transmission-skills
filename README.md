# Gear Transmission Skills

[中文](README.md) · [English](README_EN.md)

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776ab?logo=python&logoColor=white)](https://www.python.org/) [![License: AGPL-3.0-only](https://img.shields.io/badge/License-AGPL--3.0--only-blue.svg)](LICENSE) [![GitHub Release](https://img.shields.io/github/v/release/Lilililiyyy/gear-transmission-skills)](https://github.com/Lilililiyyy/gear-transmission-skills/releases)

齿轮传动设计的 Agent Skills 库，通过自然语言调用独立计算内核，完成参数分析、方案比较和结果复算。

## 目录

- [可用技能](#可用技能)
- [安装](#安装)
- [使用](#使用)
- [输出与验证](#输出与验证)
- [文档与开发](#文档与开发)
- [更新记录](#更新记录)

## 可用技能

<!-- skills:start -->

| Skill                                                                  | 主要能力                                                                            | 内核版本 | 独立计算项目                                                                  |
| ---------------------------------------------------------------------- | ----------------------------------------------------------------------------------- | -------- | ----------------------------------------------------------------------------- |
| [cylindrical-gear-analysis](skills/cylindrical-gear-analysis/SKILL.md) | 圆柱齿轮 LTCA、修形／失准比较、阶梯轴与线性轴承耦合、接触图、显式因子标准强度复算 | 0.4.0 | [Cylindrical Gear LTCA](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA) |
| [bevel-gear-design](skills/bevel-gear-design/SKILL.md) | 零偏置直齿／弧齿的几何、啮合力、名义强度及分阶段CAD／TCA／节点FE-LTCA，结果独立复算 | 0.10.0 | [Bevel Gear Design](https://github.com/Lilililiyyy/Bevel-Gear-Design) |
<!-- skills:end -->

## 安装

### 通过智能体安装

向可执行本地命令的 Codex 发送：

```text
请从这个仓库安装 Codex skills：
https://github.com/Lilililiyyy/gear-transmission-skills.git

请 clone 到稳定的本地目录，然后运行 scripts/update-codex-skills.sh --pull。
Windows PowerShell 请使用等价入口 .\scripts\update-codex-skills.ps1 --pull。
安装后用同一入口运行 --check 验证。
请保留 skills/ 下的完整技能目录，不要只复制 SKILL.md，也不要删除本地仓库。
最后使用脚本返回的 Python 解释器运行随附单工况（含图表）并独立复算，返回报告路径与结论。
```

脚本配置项目 `.venv`，安装计算与绘图依赖，并将完整 Skill 同步至 `~/.agents/skills/`。需要 Python 3.10／3.11 和 Git；`--pull` 只接受干净工作区的快进更新，`--check` 只读校验资源、导入路径和内核哈希，不执行求解。保留本地仓库用于后续计算与更新。

### 命令行安装

macOS／Linux 或 Git Bash：

```bash
git clone https://github.com/Lilililiyyy/gear-transmission-skills.git
cd gear-transmission-skills
bash scripts/update-codex-skills.sh --pull
bash scripts/update-codex-skills.sh --check
```

Windows PowerShell：

```powershell
git clone https://github.com/Lilililiyyy/gear-transmission-skills.git
cd gear-transmission-skills
.\scripts\update-codex-skills.ps1 --pull
.\scripts\update-codex-skills.ps1 --check
```

后续更新：在同一检出目录重新运行 `--pull`，再运行 `--check`。自定义目录、已有环境与其他宿主见[安装指南](docs/installation.md)。

### 手动安装

在 Python 3.10／3.11 虚拟环境中，于项目根目录执行：

```bash
python -m pip install -c constraints.txt -e ".[plots]"
```

随后注册 `skills/` 下所需的完整技能目录。默认安装器同时注册圆柱与锥齿轮技能；锥齿轮显式调用为 `$bevel-gear-design`：

| 智能体      | 注册方式                               | 显式调用                     |
| ----------- | -------------------------------------- | ---------------------------- |
| Codex       | 用户级 `~/.agents/skills/`             | `$cylindrical-gear-analysis` |
| Claude Code | 用户级 `~/.claude/skills/`             | `/cylindrical-gear-analysis` |
| WorkBuddy   | 技能管理界面导入本地技能包，并启用     | 自然语言点名                 |
| Cursor      | 可通过 `npx skills` 选择 `cursor` 目标 | 自然语言点名或技能选择器     |

平台命令、可选的 Skills CLI 和 WorkBuddy 接入说明见 [安装指南](docs/installation.md)。技能注册与 Python 环境安装均须完成。

## 使用

可以直接描述工况和设计目标：

```text
请使用 cylindrical-gear-analysis 分析外啮合直齿轮：28/56 齿，法向模数 2.5 mm，
齿宽 25 mm，压力角 20°，两轮 E=210 GPa、ν=0.3，失准 12 μm。
比较小轮 0、8、12 μm 齿向鼓形在 20、80、120 N·m 下的 TE 与压力。
采用 coupled 模型与局部压陷，32 相位、21 条带；列出其余默认值。
保存报告、图表与原始数据，并独立复算。
```

也可在已安装环境中直接运行案例：

```bash
python -m gear_transmission run skills/cylindrical-gear-analysis/assets/single_case.json --output output/example --plots
python -m gear_transmission replay output/example --output output/example_replay
```

输出目录须为新目录。随附输入：[单工况](skills/cylindrical-gear-analysis/assets/single_case.json) · [多工况修形比较](skills/cylindrical-gear-analysis/assets/crown_study.json)。

Skills v0.7.0 已包含独立求解器 v0.4.0 的内核。两边的 28/56 齿、80 N·m 轴系案例输入相同，Skills 仅在外层增加 `schema` 与 `case` 请求包装。已安装 Skills v0.7.0 的用户，将上述 `run` 命令的输入替换为 `skills/cylindrical-gear-analysis/assets/shaft_bearing_case.json` 即可运行，并沿用 `replay` 复算，无需重复安装独立包。[轴系耦合示例](skills/cylindrical-gear-analysis/assets/shaft_bearing_case.json) · [Cylindrical-Gear-LTCA v0.4.0 正式发布](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA/releases/tag/v0.4.0)

从 v0.8.0 起，轴系算例的 `report.md` 列出两根轴各自的位移、转角和轴承反力峰值。用表中的轴名、相位序号和节点号查找 `cases/case_001/shaft_nodes.csv` 对应行，即可查看带符号的分量。无轴承节点的反力留空。

多方案的标准接触比较图位于 `plots/point_NNN/07_contact_pass_comparison.png`。已有结果可按新版显示规则重绘：

```bash
python -m gear_transmission plot output/example --output output/example_replot
```

该命令校验原文件、读取原数组并生成新图，`plot.json` 明确记录未重新求解；原图和原结果保留。显示范围采用两轮实际啮合区，不能将非啮合齿根误判为漏算，或通过补压把偏载斑点画成闭合椭圆。

复现独立项目新版 **18/77 斜齿轮完整案例及接触图**：

```bash
python -m gear_transmission case --output output/helical_18_77 --plots
python -m gear_transmission replay output/helical_18_77 --output output/helical_18_77_replay
```

自然语言也可直接要求：“使用 cylindrical-gear-analysis 复现新版 18/77 完整案例，生成整齿接触压力、三周期响应、同相位压力带及显式因子强度对比，并独立复算。”

普通 `run --plots` 同样输出新版几何、三周期、瞬时压力带与整齿通过程图，采用用户实际输入；随附 MASTA 参照只在完整案例中用于对标。强度使用显式输入的评级因子及材料应力限。图义、目录及适用范围见[新版工作流](skills/cylindrical-gear-analysis/references/new-workflow.md)。

锥齿轮可以从实际几何与强度计算开始：

```text
使用 bevel-gear-design 校核随附17/47弧齿锥齿轮示例，计算几何、啮合力和名义强度。
明确示例中的材料应力限与制造假设，保存图表和原始结果，并独立复算。
```

```bash
python -m gear_transmission.bevel_cli check skills/bevel-gear-design/assets/spiral_17_47_case.json
python -m gear_transmission.bevel_cli run skills/bevel-gear-design/assets/spiral_17_47_case.json --output output/bevel --plots --reference skills/bevel-gear-design/assets/spiral_17_47_reference.json
python -m gear_transmission.bevel_cli replay output/bevel --output output/bevel_replay
```

锥齿轮 `--through geometry/strength/cad/tca/ltca` 默认到strength；CAD与接触另装 `python -m pip install -e ".[bevel-contact,plots]"`。统一LTCA保持节点FE路线；原生分布牵引FE和局部半解析API的适用范围、原始场及复算边界见[锥齿轮运行说明](skills/bevel-gear-design/references/runtime.md)。准双曲面与整机寿命不在当前流程内。

需要查看承载接触诊断图时，给锥齿轮 `run` 命令加上 `--through ltca --contact-diagnostics`，并指定新输出目录。该选项会启用绘图。可生成的图和省略原因见 `figures/zh/manifest.json`。请分别核对计算完成阶段、设计应力目标和外部参照对比结果。

## 输出与验证

- `report.md`：主要指标、方案权衡与模型范围。
- `run.json` 与 `cases/`：输入、代码身份、原始数组和求解诊断。
- `replay.json`：重新求解后的输入、汇总量与全数组比较。

完整 `case` 另存 `workflow_summary.json`、`strength.json`、`ltca/` 与 `sensitivity/`；所有结果以 `run.json.cases` 登记的目录为准。

## 文档与开发

- [安装指南](docs/installation.md)：环境、宿主注册、自然语言安装与复算检查。

- [开发说明](docs/development.md)：目录职责、内核快照与新增 Skill 的约定。

- [输入契约](skills/cylindrical-gear-analysis/references/input-contract.md) · [结果定义](skills/cylindrical-gear-analysis/references/results.md)。

- [锥齿轮输入与单位](skills/bevel-gear-design/references/input-contract.md) · [结果与限制](skills/bevel-gear-design/references/results.md) · [来源映射](docs/bevel-source-map.json)。

`skills/` 保存技能，`packages/` 保存内核快照，`src/gear_transmission/` 提供调用与复算。计算源码和原接口保持独立维护。

## 许可与商业授权

本项目采用 [AGPL-3.0-only](LICENSE)。如需闭源集成，可[联系作者](https://github.com/Lilililiyyy)获取商业授权。

## 更新记录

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
