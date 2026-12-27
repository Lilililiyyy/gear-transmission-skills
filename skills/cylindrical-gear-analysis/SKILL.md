---
name: cylindrical-gear-analysis
description: 调用独立内核完成圆柱齿轮 LTCA、双轴自适应离散收敛、局部边界加密、修形及失准比较，可耦合阶梯轴与线性轴承。输出 TE、刚度、瞬时压力带与整齿接触图（支持中英文），保存可复算结果。适用：cylindrical spur/helical gear LTCA, lead crowning & profile modification trade-off, adaptive mesh convergence, shaft-bearing coupling, ISO 6336 explicit-factor strength check.
license: AGPL-3.0-only
---

# 圆柱齿轮承载接触分析

使用随本项目保留的 `gear_contact` 重建计算内核完成计算。新增 `gear_transmission` 负责输入适配、后处理接入、保存和复算。运行结果必须来自实际调用，不能凭语言模型记忆或样例响应生成数值。

## 输入与方法选择

先读 [输入与单位契约](references/input-contract.md)，按用户任务整理几何、材料、修形、载荷、失准和离散。只追问影响本任务且当前资料中缺失的信息；用户接受默认值时把假设写入请求的 `assumptions`。

单工况使用 `case`；修形候选比较再给 `study.designs` 与 `study.operating_points`。比较任务的载荷、失准和小轮修形分别放在工况及候选中，不能同时在 `case` 指定。压力上限须来自用户明确依据，不自行推断许用值或隐藏评价权重。

比较时显式说明 `study.pressure_metric`：默认 `center` 为中心压力，`endpoint` 为独立端点压力并要求实际端点数据。报告、压力约束及Pareto采用相同指标；不能以中心压力替代缺失端点。所选值与原生摘要中的中心值分开保存，方案比较图位于 `plots/study/`。

用户要求复现独立项目新版 18/77 案例或其 MASTA 对标图时，读 [新版完整工作流](references/new-workflow.md)，使用 `case --plots`；它保留原案例、载荷层级、显式强度因子、配准和后处理。普通参数分析继续使用 `run`，不能用随附案例替换用户的几何、修形或载荷。

默认模型是 `coupled` 固定齿根弹性降阶模型及局部线接触压陷。ISO模式需要明确的 `iso_settings` 和 `local_contact=false`，避免重复计入局部压陷。不要为得到期望曲线而切换模型或修改采样相位。

用户提供两轴和轴承参数时，在 `case.shaft_system` 配置两根阶梯轴及刚性箱体上的线性轴承，使用 `coupled` 或 `independent` 模式。轴段、节点、刚度和结果定义见[输入与单位契约](references/input-contract.md#轴系耦合)，可运行示例见 [shaft_bearing_case.json](assets/shaft_bearing_case.json)。

外啮合两轮螺旋角等值异号，内啮合同号；内齿圈放在 `wheel`，齿数为正整数。扭矩为已选受载面的非负幅值；失准为有效重叠齿宽右端减左端的法向间隙。修形正值表示材料去除。不要根据数值大小猜单位。

## 执行

环境或导入有问题时读 [运行说明](references/runtime.md)。使用安装本项目的Python执行本Skill的 `scripts/run_ltca.py`；脚本及请求采用绝对路径，不依赖当前工作目录。

```text
python <本Skill绝对目录>/scripts/run_ltca.py check <请求.json>
python <本Skill绝对目录>/scripts/run_ltca.py run <请求.json> --output <尚不存在的结果目录> --plots --lang zh
python <本Skill绝对目录>/scripts/run_ltca.py adaptive <请求.json> --output <尚不存在的结果目录> --plots --lang zh
python <本Skill绝对目录>/scripts/run_ltca.py replay <原结果目录> --output <尚不存在的复算目录>
```

`--plots` 需要绘图依赖；仅计算可以省略；英文图表传 `--lang en`。需要验证条带与相位数离散收敛时使用 `adaptive`（或在单工况请求内附 `adaptive` 块），并在内置齿梁模式下按需启用 `case.refine_boundaries=true` 做局部边界二分。示例输入在 `assets/single_case.json` 与 `assets/crown_study.json`，只有用户要求示例或输入确实一致时才直接运行。

多方案的统一色标接触比较图由标准流程生成，位于 `plots/point_NNN/07_contact_pass_comparison.png`；三周期曲线在同一目录。默认交付这些图，使用源工程的显示范围与色带。用户明确要求另作排版时再新增图表，并保留原图及显示定义；不要为排版改写已安装库。

只修正旧结果的图表时，执行 `python <本Skill绝对目录>/scripts/run_ltca.py plot <原结果目录> --output <新图表目录>`。它先校验保存文件，只读原数组，`plot.json` 明确记录未求解、未复算；用户要求数值复算时仍执行 `replay`。

先校验，再实际求解。`check`通过只说明结构与基本参数有效。命令非零退出或 `run.json` 未完成时，读取诊断并说明失败阶段，不把部分输出写成成功报告。修改输入后在新目录运行。

用户要求可复算交付时，必须执行 `replay` 并检查 `replay.json.passed`。复算会校验原文件、源码和数值环境，并重新求解，不读取原数组作为响应。

## 交付与解释

读 [结果定义](references/results.md)，查看 `report.md`、`run.json`、各工况 `summary.json` 与 `diagnostics.json`；有比较任务时还读 `study.json`。向用户给出主要指标、方案权衡、输入／报告／数据的可用路径、求解与复算状态。

TE法向长度与角度TE分别解释；刚度是N/m，不能解释为扭转刚度。峰压取原求解值，显示插值不能改变指标。瞬时Hertz带与周期包络分别标注；未覆盖区域不能补为确定零压。

`--plots` 输出新版几何、三周期、瞬时压力带、材料坐标与整齿通过程图。通过程重复材料点取最大值，齿顶延伸分支另存；无独立端点的模型明确采用中心压力。三个展示周期是同一稳态周期重复。不能把新显示方式误称为更高计算精度。

整齿图默认显示两轮实际啮合展长交集，而不是小轮整段渐开线；非啮合齿根不应被误读为漏算。中心条带仅在自身积分单元内提供边界显示支撑，未新增独立端点压力。偏载斑点可延伸到齿宽或啮合边界，不能为画出闭合椭圆而补压。

明确区分执行完成、求解退出条件通过、数值复现、离散收敛、原组件对标和物理试验验证。当前运行未执行的验证保持未验证。给定候选的非支配结果不表示全局最优，也不保证所有指标同时改善。

显式因子标准强度仅复算给定因子与材料应力限的组合链；用户未提供时不能自行填充。用户要求完整标准评级、材料寿命、动态噪声、完整二维自由边界接触或整套传动系统结论时，说明当前能力缺口。
