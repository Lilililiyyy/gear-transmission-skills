# 接口与数据契约

[中文](api.md) · [English](api.en.md)

<a name="two-stage-ngw"></a>

## 双级 NGW 串联初算

`two_stage_geometry(first, second)` 逐级返回分度圆直径、中心距、装配与根切筛查，并给出总速比。`continuous_ring_nominal_match` 仅比较两段内齿的齿数、模数和压力角。`analyze_two_stage` 在此基础上按 H₁ 刚接 S₂ 传递稳态扭矩和可选的转速。两参数均为 `PlanetaryStage`，分别对应电机侧和输出侧。

```python
from robot_joint import PlanetaryStage, analyze_two_stage

first = PlanetaryStage(18, 27, 72, 3, 0.001, 0.008)
second = PlanetaryStage(24, 24, 72, 3, 0.001, 0.008)
result = analyze_two_stage(first, second, motor_torque_n_m=1, motor_speed_rad_s=200,
                           first_efficiency=0.90, second_efficiency=0.80)
print(result["stages"][1]["sun_input_torque_n_m"], result["output_torque_n_m"])
```

本示例假设效率 0.90 和 0.80，级间为 4.5 N·m，输出为 14.4 N·m、10 rad/s。效率默认 1，取值范围为 (0, 1]，集中扣在各级输出端。`nominal_tangential_force_n` 为按本级太阳轮输入得到的单路幅值。扭矩和转速有符号，反向旋转时仍要求电机驱动。省略转速时不计算功率，输出转速为 `None`。单级分载求解器以无损行星架扭矩为边界，不能直接用扣除损耗后的扭矩还原输入齿面力。[C05 无损复算与分级接触](two_stage_ngw.md)

## 由需求生成候选关节

`design_joint_from_requirements(requirements, *, rating_for_stage=None)` 根据速比、空间和部件参数搜索指定范围。结果包含 `candidates`、`selected` 和 `selected_result`。后者有入选时为 `JointResult`，可直接交给既有导出接口，未入选时为 `None`。字段、单位、校核预算和状态见[独立选型](requirements_design.md)。

## 可选销、行星轴承与母线校核

`analyze_joint` 可用 `carrier_structure` 由梁系尺寸生成结构路径柔度、逐工况错位和输出轴承反力。此模式要求 `pin_stiffness_source="pin_geometry"`，以及与布置匹配的双轴承坐标。显式 `support`、`extra_compliance_m_per_n` 和 `alignment_maps` 与梁系模式互斥。原有显式支承用法保持兼容。输入和结构假设见[双齿宽结构案例](mn8014_structure.md)。

轴承和架板宽度可用共用标量或自电机至输出侧的二元数组，单位 m。可选 `carrier_structure.bearing_seat` 由端盖外周半径、座筒外径、辐板宽/厚、数量和端盖中面到近支点中心的轴向距离生成两站耦合柔度。启用后滚动体自身弹簧与端盖串联，返回原有反力以及五分量外圈相对端盖的局部位移。配置和可复算角点见[装配与轴承座](mn8014_assembly.md)。

`planet_support={pins,bearing_ratings}`只在显式配置时计算；参数及公式见[销与行星轴承](planet_support.md)。销的静强度利用率取各项`实际应力×要求安全系数/许用值`最大值，`planet_pin_static`要求不大于1并参与总体初筛。默认销刚度仍由显式输入给定；选择`load_sharing.pin_stiffness_source="pin_geometry"`后，先由销几何和材料计算刚度，再协调分载/LTCA，最后使用最终反力校核。行星轴承缺省静安全要求1；基本L10只在指定寿命下限时参与判定。

`dc_bus`直接传入`dc_bus_screen`，使用`motor.segments[*].electrical_power_w`，保留电机损耗和转子惯性影响，不以负机械功率替代回馈电功率。`dc_bus_maximum_voltage`用当前模型最高电压与输入上限比较并参与总体初筛；`dc_bus_minimum_voltage`因理想无限供能电源假设而保持`not_evaluated`，不冒称真实欠压校核。母线详细模型见[母线说明](dc_bus.md)。

```python
import json
from pathlib import Path
from examples.check_planet_support import default_assumptions
from robot_joint import analyze_joint

config = json.loads(Path("examples/dfki_pendulum_case.json").read_text(encoding="utf-8"))
candidate = default_assumptions()["candidates"][1]
config["planet_support"] = {key: candidate[key] for key in ("pins", "bearing_ratings")}
config["dc_bus"] = {
    "capacitance_f": 0.01, "source_voltage_v": 48,
    "minimum_voltage_v": 42, "maximum_voltage_v": 60,
    "inverter_motoring_efficiency": 0.95,
    "inverter_regenerating_efficiency": 0.95,
    "absorption_power_limit_w": 10,
}
config.setdefault("design_limits", {})["maximum_pin_stiffness_relative_difference"] = 0.1
result = analyze_joint(config)
```

这里的销参数和母线参数均是新增设计假设，不能解释为原实物规格。`JointResult`在原9个位置字段后保留`planet_support=None`和`dc_bus=None`，末尾增加`pin_stiffness=None`，旧构造接口保留。主流程始终返回实际刚度记录。导出另存`planet_support.json`、`dc_bus.json`及`pin_stiffness.json`；缺配的可选结果写JSON null防止旧文件残留。summary增加销静利用率、销刚度相对差、行星轴承基本静安全/小时寿命及最高母线电压；缺配指标为null、相关check_details为`not_evaluated`。

## 销刚度来源与采用值

`resolve_pin_stiffness(planet_count, sharing, *, pins=None)`解析逐销刚度与来源，不求解载荷，不修改输入。`sharing.pin_stiffness_source`支持：

- `"specified"`（缺省）：`pin_stiffness_n_per_m`必须为正有限标量或长度等于行星数的数组，保持原直接输入路径。
- `"pin_geometry"`：必须提供完整`planet_support={pins,bearing_ratings}`；`pins`可为共享对象或逐行星参数列表。`pin_stiffness_n_per_m`可省略；若提供，仍校验合法性并保存于`specified_input_n_per_m`，但`specified_input_used=false`。

销几何、E/ν及剪切系数见[完整输入](../examples/dfki_pin_geometry.json)。尺寸采用m，E采用Pa，采用刚度为切向N/m。线性平均弯剪刚度与载荷幅值无关，在分载前确定；后续两副齿面与系统仍按原力变化、路径残差及最大迭代数要求协调。

`result.pin_stiffness`与导出同名JSON含`source`、`adopted_pin_stiffness_n_per_m`、原显式输入、`planets`逐销来源/柔度/提示及`coupling.cases`逐工况收敛状态、次数、路径残差m、相对力变化和输出扭矩残差N·m。每个`case.sharing`也记录采用值与来源，BOM使用采用值；`result.inputs`保留原请求。

几何模式下`planet_support.summary.system_stiffness_was_updated=true`表示分载前采用几何刚度，不表示后处理增加了反馈迭代。独立`assess_planet_support`仍只做后处理。刚度一致性比值1是接入检查，短粗销适用性、三维支承和实物标定分别评价。直接调用低层`coupled_planet_contacts`时须先解析来源并仅传入数值刚度，几何选项应通过`analyze_joint`使用。

## 调用流程

`analyze_joint(config) -> JointResult`：解析JSON兼容的命名配置，计算所有工况。原配置不修改。`export_joint(result, output_dir, plots=False)`：导出输入、诊断、全数组与报告。`compare_joint_designs(configs)`：重算每个完整候选；`results`保留原结果对象，`candidates`给出可序列化比较表，只在已配置约束通过的候选内判定Pareto非支配。

`constraint_margins(result)`返回逐判据有符号绝对/相对裕量和可追溯危险位置；`export_joint`默认另存`constraint_margins.json`。零限值不构造百分比，未评价/未配置项不产生裕量。

`calibrate_torsion(fit_samples, verification_samples, *, absolute_torque_window_n_m, fixture_compliance_rad_per_n_m, verification_limit_rad)`拟合两侧承载分支并返回独立留验结果。样本采用`run_id, flank, torque_n_m, angle_rad`字段。`compare_torsion_model(config, calibration)`在相同扭矩下复算，使用拟合组对齐一个公共角零点。输入约定、输出和命令行用法见[双向扭转标定](torsion_calibration.md)。

`analyze_joint_envelope(config, scenarios, *, required_checks)`自动包含名义方案，对明确列出的装配/支承情景重算完整任务；返回`scenarios`、`worst_checks`、`all_scenarios_accepted`及原`results`对象。`export_joint_envelope(study, output_dir)`导出完整采用输入、CSV、双语报告及清单。所需判据缺失或任一已配置项失败均阻止情景通过；不收敛直接报错。输入白名单、判据名和有限域解释见[设计裕量](design_envelope.md)。这是新增独立接口，原单方案计算与`JointResult`布局不变。

## 主要输入

|字段|含义|
|---|---|
|`schema_version`|当前为1|
|`case_id`|方案标识，输出目录由调用者单独指定|
|`stage`|`sun_teeth,planet_teeth,ring_teeth,planet_count,module_m,face_width_m,pressure_angle_rad`|
|`duty_segments`|每段`duration_s,output_torque_n_m,output_speed_rad_s,output_acceleration_rad_s2,output_wrench`；可附`label`|
|`load_sharing`|初始两副刚度、逐销刚度、太阳径向刚度、两工作面的路径误差，可附额外凝聚柔度|
|`mesh`|材料、相位/条带数、弹性模型、正反工作面两副修形、给定失准与可选传递矩阵|
|`support.stiffness_matrix`|6×6互易正定结构刚度；须排除齿面和已经进入行星路径的柔度|
|`support.reference_offset_m`|可选，缺省0；结构K参考点到输出载荷端口的有符号z距离，m|
|`bearings`|两支承跨距、载荷点偏置、轴向分担和两组评级参数|
|`motor`|同一电流基准的Kt/R、连续/峰值转矩、基速/最大速度、转子惯量和损耗系数|
|`drive`|正向/回驱效率、输入侧静态制动转矩与安全系数|
|`thermal`|两个热容、各对环境热导、节点耦合热导、环境温度；单次模式可给初温|
|`thermal_mode`|`single_duty`或`periodic_steady`；缺省前者，示例选择周期稳态|
|`precision`|总自由侧隙、编码器计数/安装侧、装配误差上界|
|`rating`|可选；`sun_planet`与`planet_ring`分别给定mesh/gear因子及限值|
|`fatigue`|可选；`stress_history_pa`、S-N参考应力/循环数/斜率及可选抗拉强度|
|`planet_support`|可选；`pins`为简支圆销弯剪/许用参数，`bearing_ratings`为行星轴承显式容量与全部目录系数|
|`dc_bus`|可选；电容、源/最低/最高电压、逆变驱动/回馈效率，可附外部吸收功率上限与初始电压|
|`design_limits`|可选的压力/角度/温度/均载/热点谱损伤上限，以及刚度、强度安全系数、轴承静安全/小时寿命下限|

完整可编辑字段示例见`examples/dfki_pendulum_case.json`，需求与来源见`examples/dfki_pendulum_requirements.json`。嵌套工作面、修形和载荷分配中的未知字段报错，防止拼写错误静默失效。

案例重建时，保存工况与公式生成的有限SI数值采用rtol=2e-12、atol=2e-12校验，允许不同系统数学库的末位差异；字段、标签、工况顺序和六分量布局保持精确匹配。超过容差的实际输入变更明确报错。

## 单位、坐标和分支

- 六分量广义载荷顺序为`[Fx,Fy,Fz,Mx,My,Mz]`，位移为`[x,y,z,θx,θy,θz]`。长度m、角度rad、力N、力矩N·m。刚度的混合块具有对应的力/位移单位，必须满足虚功互易。
- `output_wrench`在输出载荷端口给定，是设计需求坐标；`Mz`与`output_torque_n_m`同值同号。正扭矩选positive工作面，负扭矩选negative。电机驱动/回驱按`T·ω`判别，工作面按T判别。接入测力仪数据时先区分“关节施加给负载”和“负载施加给关节”的作用/反作用，再统一为本接口符号，不能直接混用反力。
- 固定环NGW输出为行星架，`ratio=1+zr/zs`。太阳轮—行星轮副以太阳轮为pinion，行星轮为wheel；行星轮—内齿圈副以行星轮为pinion，内齿圈为wheel。内齿圈齿数保持正整数。
- `positive_path_gaps_m/negative_path_gaps_m`是每颗行星两副合并的切向等效路径误差，正值推迟承载，不是厂商原矩阵协议。全局自由侧隙另由`precision.output_backlash_rad`给定，不应在路径中重复计入同一项。
- `sun_mesh/ring_mesh`刚度为法向N/m；销刚度为切向N/m；最终输出刚度为N·m/rad。初始刚度仅为协调迭代初值。
- `alignment_maps`各为`planet_count×6`，由输出载荷端口的结构位移得到每副齿宽两端的法向间隙差m。转动列单位m/rad，平移列m/m。映射须与端口位移同坐标同符号，示例采用行星架倾转的降阶假设。
- 修形遵循复用模块的正去除量约定。单副`pinion/wheel`修形可采用参数、测量曲线、测量曲面或组合；正反工作面分别配置，不隐含镜像。
- 额外路径柔度矩阵允许半正定，总柔度须正定；不得再次包含已经计入的齿面、销和太阳支承。

## 结构参考点与返回值

`support_response(wrench, stiffness_matrix, *, reference_offset_m=0.0)`把端口载荷转换到K的参考点求解。令`h=reference_offset_m`、`r=[0,0,h]`，则`Mref=Mport+r×F`；端口平移为`uref+θref×r`，转角保持不变。矩阵形式为`uport=B uref`、`Wref=Bᵀ Wport`，其中`B[0,4]=h`、`B[1,3]=-h`，其余为单位阵。端口柔度为`Cport=B K^-1 Bᵀ`，虚功保持一致。

|返回字段|参考点与含义|
|---|---|
|`generalized_displacement`|输出载荷端口的6分量位移，m/rad|
|`displacement_m`, `rotation_rad`|同一端口的平移和转角|
|`reference_offset_m`|采用的有符号z偏置，m|
|`reference_wrench`|K参考点的6分量载荷，N/N·m|
|`reference_generalized_displacement`|K参考点的6分量位移，m/rad|
|`load_point_compliance`|端口6×6柔度；混合块按对应位移/载荷单位|
|`diagnostics.virtual_work_residual_j`|两参考点虚功差，J|

`bearings.load_offset_m`以双输出轴承中点为原点；它独立于结构偏置。K已经凝聚在端口时，结构偏置应为0，即使端口相对双轴承中点悬伸。当前案例显式使用`support.reference_offset_m=0`与`bearings.load_offset_m=0.012`。工程导出的`coordinate_references`分别登记轴承中点、载荷端口和K参考点；齿轮平面的实际轴向位置没有输入时不补造。

## 方案限值

`design_limits`保留原有压力/角度/温度上限和强度/轴承安全系数、轴承小时寿命下限，并增加：

|字段|比较方向|评价范围|
|---|---|---|
|`minimum_output_torsional_stiffness_n_m_per_rad`|实际值≥限值|全部工况的最小局部输出扭转刚度，N·m/rad|
|`maximum_load_share_factor`|实际值≤限值|有载工况最大行星均载系数；全零载时未定义|
|`fatigue_damage_per_input_history`|实际值≤限值|给定热点标量谱的Miner损伤；无目标服役小时数映射|
|`maximum_pin_stiffness_relative_difference`|实际值≤限值|销平均弯剪刚度与系统给定kpin的最大相对差；未配置该限值时只作诊断|
|`minimum_planet_bearing_static_safety_factor`|实际值≥限值|行星轴承显式评级参数下的基本静安全；配置行星支承后缺省要求1|
|`minimum_planet_bearing_basic_l10_hours`|实际值≥限值|行星相对行星架转速的基本L10小时数，仅在明确指定下限时判定|

当前案例选择刚度≥20000 N·m/rad、均载系数≤2、给定谱损伤≤1，均是**本例新增设计假设，不是DFKI实物规格**。案例系统采用64相位×26条带，局部接触分析可独立加密。

## 输出与诊断

`result.cases[j]`包含`sharing,contacts,ratings,support,bearing_reactions,precision,speeds,kinematic_exposure`。`contacts`为两副各N个`gear_contact.AnalysisResult`，按行星角度顺序排列。每个相位保留接触线、条带、间隙、载荷、活动掩码、压力和刚度。

`sharing.coupling`登记迭代次数、路径残差和历史；协调未收敛抛出`CouplingConvergenceError`。最终局部切线冻结评级参数，周期平均位移对应各相位柔度的平均；不等同重新评级工况的有限差分刚度。无载时滞后角约定0，首次接触路径量及右切线另存。

`summary.configured_checks_pass`只汇总已评价的约束。配置强度时，最低接触/齿根安全系数缺省要求1；轴承静安全缺省要求1。给定热点疲劳谱时，其损伤缺省要求≤1，可显式指定更严格上限。轴承小时寿命、最小刚度和最大均载系数只在给出相应限值时参与判定。疲劳损伤仅评价输入谱，不自动关联目标服役小时数。

`summary.checks`保留已评价项目的布尔结果；`summary.check_details[name]`提供`status,actual,threshold,relation,scope`。状态为`passed`（通过）、`failed`（未通过）、`not_configured`（已算实际值但未设限值）、`not_evaluated`（缺少输入或当前量未定义）。后两者不算作通过；对缺失评价量强行配置限值会报错。电机峰值检查的实际值是逐工况最大峰值包络利用率，连续初筛为按转速包络归一化的转矩RMS；两者限值均为1。

`summary.assessment_coverage`登记输出轴承基本L10、热点疲劳和未覆盖的行星销强度、行星轴承寿命、内齿圈/行星架/壳体强度、母线吸能/驱动器、同步动力学、制造干涉及实物验证。已配置约束通过不能替代这些缺失的设计工作。

`geometry.undercut_screen`给出标准全齿高零变位齿条的连续齿数阈值、太阳/行星外齿的根切风险与未覆盖项；`automatic_design_rejection=false`。它不评价实际刀尖、内齿干涉和尖顶，不能当作制造验收。

未配置`rating`时各工况ratings为空，汇总安全系数为null；未配置fatigue时返回未配置状态。零载未定义安全系数/无损伤寿命返回null，不能读为已通过所有物理失效模式。

`manifest.json`保存导出文件SHA256。JSON非有限的未定义统计量输出null；NPZ不用对象数组或pickle。原始计算节点与展示图分开保存。


## 接触压力显示接口

通过程显示使用`robot_joint.contact_display`，直接读取原`AnalysisResult`，不回写载荷或刚度：

```python
from robot_joint.contact_display import contact_pass_data, instantaneous_contact_data

# contact为逐行星、逐副保存的gear_contact.AnalysisResult。
passage = contact_pass_data(contact, samples=(201, 241))
instant = instantaneous_contact_data(contact, normal_points=301)
```

`contact_pass_data(result, *, samples=(201,241), face_coordinate_m=None, roll_distance_m=None)`返回小轮材料坐标显示字典。`face_coordinate_m`从小轮左端起算，`roll_distance_m`为小轮展长，均为一维SI坐标；`pressure_pa_x_y`按[齿宽点, 展长点]排列。可显式传入原参照坐标进行逐点核对。`samples`保存原压力点，`ordinary_samples`排除延伸分支，`boundary_display_samples`仅记录中心模型首末条带的边界显示支撑，不是新增独立端点解。凸包外为NaN。`member_contact_pass_data(result,member="wheel",**kwargs)`按精确共轭关系换至大轮材料坐标，内外啮合分别保持同向/反向。`draw_contact_pass(ax,data,maximum_pa=...,title=None,language="zh",member="pinion")`绘制同一定义的压力及等压线。

`instantaneous_contact_data(result, *, phase_index=None, tooth_pair_index=None, normal_points=301)`选择一对齿、一个相位，返回`s_edges_m`、`normal_edges_m`、`pressure_pa_s_n`及`source_*`原值。矩阵按[沿接触线单元, 法向单元]排列，函数采用SI，图中才把沿线转mm、法向转μm；两轴显示比例不同。`normal_points`须为不小于21的整数。默认通过`interior_snapshot`在其支持范围内选择内域相位；显式给相位而不选齿对时，选择该相位峰压节点所属齿对。中心模型保持各原条带常值，独立端点模型仅作端点分段线性显示细分。瞬时与通过程不能逐像素比较。

局部函数另返回`source_total_force_n`、`display_integrated_force_n`、`display_relative_force_error`。后者为`(显示积分−原合力)/原合力`的有符号无量纲差，原合力为0时定义为0。中心常值分支的解析Hertz积分与原条带力满足恒等式；独立端点分支分别插值峰压与半宽，显示积分不保证与原中心条带合力相等。保留原`source_*`不是显示积分守恒声明，接口不重新归一化压力，见[18/77局部示例及边界](contact_patterns.md)。

批量结果`pattern.npz`保留原字段，追加`pass_face_coordinate_m`、`pass_roll_distance_m`、`pass_pressure_pa_x_y`、`pass_samples`、`pass_ordinary_samples`、`pass_boundary_display_samples`及`local_s_edges_m`、`local_normal_edges_m`、`local_pressure_pa_s_n`。`--replot`先校验SHA清单再重绘；显示插值不增加求解点或接触边界求解。

`interior_snapshot`、`build_contact_pattern`与`export_contact_pattern`提供附加的有限Hertz带分析，包络字段`sweep_pressure_pa`与材料坐标峰压显示属于不同的量，见[接触分析](contact_patterns.md)。
