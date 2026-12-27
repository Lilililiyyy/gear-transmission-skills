# MN8014 20 mm 实装尺寸验收与四工况复算

[中文](mn8014_as_built.md) · [English](mn8014_as_built.en.md)

用一台样件的实测尺寸和不确定度检查总长、局部净距、浮动轴承支承和齿宽覆盖。尺寸验收通过后，将各项测量中心值回填到 20 mm 柔性座模型，比较原四段载荷谱的峰值齿面压力、输出扭转切线刚度和逐行星错位。尺寸判定采用 20 °C 参考状态，服役温升的设计角点见[装配闭合分析](mn8014_assembly.md)。

## 采集尺寸

以电机安装面 **A** 为零，向输出端为正。**B** 是壳体与端盖金属贴合面，**C** 是近输出端定位轴承外圈的输出侧端面。使用同一台样件的量测记录，保存样件编号、测量温度和量具或校准记录来源。量值及绝对不确定度均用 mm。

|测量对象|记录依据|
|---|---|
|电机、壳体与端盖|电机端面相对 A 的突出量、A 至 B、B 至 C、端盖辐板和止挡厚度、浮动座孔有效长度|
|输出轴与套圈|近齿轮侧及近输出侧两内圈的宽度、近齿轮侧外圈宽度、间隔套、轴肩、轴端伸出|
|旋转架板与齿轮|两架板分别的厚度、两板内侧间距、行星轮与太阳轮齿面宽、内齿圈工作宽及其中心离 B 的距离|
|带符号偏置|定位内圈输出端面相对 C 的偏置 `locating_offset`，浮动外圈中心相对同侧内圈中心的偏置 `near_outer_offset`，行星轮与太阳轮工作面中心相对行星腔中心的偏置 `planet_offset`、`sun_offset`。向输出侧为正|

使用[空白实测模板](../examples/mn8014_as_built/template.json)，先填写样件编号和记录来源。未测项可保留为 `null`，按 [20 mm 图样参数](../examples/mn8014_assembly.json) 的尺寸名称录入。对经过选配的垫片，记录其组装后产生的实际位置或间距，并保留垫片和量测的来源。对可轴向移动的行星轮和浮动外圈，以覆盖装配行程两端及测量误差的区间核对净距。三颗行星共用宽度与偏置字段，尺寸验收区间应覆盖三颗行星。轴承与端盖测量口径见 [20 mm 装配尺寸链](mn8014_assembly.md#装配尺寸链)。

|JSON 字段|填写内容|
|---|---|
|`schema_version`、`drawing_revision`、`datum_convention`|依次填 `1`、`mn8014_assembly_v0.8.1` 和 `MN8014_A_B_C_Z+`|
|`specimen_id`、`data_kind`、`source_ref`|样件编号、来源类别和原始记录。实物测量填 `measured`，合成验收填 `synthetic`|
|`measurement_temperature_c`、`reference_temperature_c`、`temperature_correction_ref`|记录实际测量温度，参考温度填 20。测量温度为 20 °C 时，换算记录填 `null`。其他温度先将尺寸和不确定度归算到 20 °C，再给出换算记录的引用|
|`dimensions`|按图样记录 23 项。每项填 `value_mm` 和非负的 `uncertainty_mm`，可用 `source_ref` 标明该项的量具、校准或测量记录|

### 逐行星轴向止点

沿用图样 `mn8014_assembly_v0.8.1`。逐颗测量行星轮工作面中心在装配后两个轴向止点的位置，以两块行星架板内侧之间的腔体中面为零，向输出端为正。分别推靠电机侧和输出侧，记录 `zL` 和 `zR`，两者的正负均由读数相对中面的位置决定。如量工作面端部，按实测工作齿宽换算至工作面中心，并将换算和基准的不确定度计入各止点。读数和绝对不确定度统一归算至 20 °C。[20 mm 图样参数](../examples/mn8014_assembly.json)

|行星|电机侧止点 `zL ± uL` / mm|输出侧止点 `zR ± uR` / mm|导向垫片（侧别、编号、总厚度 / mm）|测量记录编号（含量具与校准引用）|
|---|---:|---:|---|---|
|P1|—|—|—|—|
|P2|—|—|—|—|
|P3|—|—|—|—|

用每颗行星的同一对读数算两项。轴向窜动量为 `T = zR − zL`，用区间 `T ± (uL + uR)` 检查 **0.16–0.24 mm**。行程中点偏差为 `M = (zL + zR)/2`，用区间 `M ± (uL + uR)/2` 检查 **±0.04 mm**。区间完全落在限值内才通过。与允许范围无交集时判超限，重叠但跨界时待复测。

三颗行星分别通过两项后，取所有电机侧止点下界的最小值 `L = min(zL − uL)`，以及所有输出侧止点上界的最大值 `H = max(zR + uR)`。将 `(L + H)/2` 和 `(H − L)/2` 分别写入 `dimensions.planet_offset.value_mm` 和 `uncertainty_mm`，在该项的 `source_ref` 中登记止点记录编号。这一包络供尺寸链检查净距及齿宽覆盖，图样允许范围为 **[−0.16, +0.16] mm**。

**合成例（mm）**。下列两止点均为读数 ±0.005 mm。

- P1 为 −0.100 和 +0.100。窜动区间 [0.190, 0.210]，中点区间 [−0.005, +0.005]，两项通过。
- P2 为 −0.050 和 +0.150。窜动区间 [0.190, 0.210] 通过，中点区间 [+0.045, +0.055] 超限。
- P3 为 −0.085 和 +0.080。窜动区间 [0.155, 0.175] 跨过下限，待复测。中点区间 [−0.0075, +0.0025] 通过。

这三组止点的合并包络为 [−0.105, +0.155] mm，若编码为 `planet_offset`，即 `value_mm = 0.025`、`uncertainty_mm = 0.130`，落在图样包络内。逐颗结果仍须保留，合成件因 P2 中点超限判定不合格，P3 仍需复测。

## 判定与复算

每项测量以中心值加减绝对不确定度形成确定性输入区间。同一尺寸在闭合式中出现多次时先合并系数，再传播区间。例如架板至端盖间隙中的 A 至 B 在两位置相减时抵消。多处合成的闭合量使用保守区间。程序核对单项图样尺寸范围、73 mm 包络上限和局部功能闭合限值。

|判定|含义|
|---|---|
|通过|尺寸区间满足所有适用限值|
|超限|至少一项尺寸区间完全落在不合格侧，即使总长合格也保留局部超限判定|
|待复测|缺少尺寸，或至少一项区间跨越限值。已确定的超限优先判为超限|

通过后，复算依次使用 `forward`、`reverse`、`hold` 和 `backdrive` 四段工况，输出扭矩分别为 18、−16、10 和 7 N·m。计算结果以 [0.8.1 名义柔性座](../examples/results/mn8014_assembly/nominal_flexible.json) 为比较基准。四段模型复算采用测量中心值、三颗行星共用的有效齿宽与现有轴承座模型参数。轴向偏置参与局部间隙和齿宽覆盖判定。尺寸区间验收与工况计算各自记录，工况结果适用于所建模的样件状态。

## 三组合成数据

|输入样例|尺寸判定|控制量及结果报告|
|---|---|---|
|[通过](../examples/mn8014_as_built/pass.json)|通过|总长为 72.265–72.303 mm，电机至架板间隙为 0.984–1.088 mm。[四段复算](../examples/results/mn8014_as_built/pass/report.json)|
|[局部间隙超限](../examples/mn8014_as_built/interference.json)|超限|总长为 72.265–72.303 mm，电机至架板间隙为 −0.298 至 −0.194 mm。[超限报告](../examples/results/mn8014_as_built/interference/report.json)|
|[临界待复测](../examples/mn8014_as_built/remeasure.json)|待复测|A 至 B 测得 61.329 ± 0.006 mm，区间跨越 61.330 mm 图样上限。[待复测报告](../examples/results/mn8014_as_built/remeasure/report.json)|

这些合成验收数据用于验证尺寸传播、判定和复算流程。通过组的四工况峰压为 56.392 MPa，较名义的 56.370 MPa 高 0.022 MPa。最小输出扭转切线刚度从 5017.59 变为 5013.97 N·m/rad。各段错位差值见 `replay.duties` 中的 `delta_misalignment_m`。

```bash
python -m examples.mn8014_as_built --measurement examples/mn8014_as_built/pass.json --output output/mn8014_as_built/pass
python -m examples.mn8014_as_built --measurement examples/mn8014_as_built/interference.json --output output/mn8014_as_built/interference
python -m examples.mn8014_as_built --measurement examples/mn8014_as_built/remeasure.json --output output/mn8014_as_built/remeasure
```

指定输出目录中的 `report.json` 记录尺寸与闭合判定。通过尺寸验收后，报告还包含 `replay.joint_input` 和与名义方案的四工况比较。退出码 `0` 表示尺寸验收与四工况校核均通过，`1` 表示已确定尺寸超限或四工况校核超限，`3` 表示待复测，`2` 表示输入或运行错误。
