# 请求、单位与默认值

以下为常规 LTCA 请求协议；复现独立项目的新版完整案例时，使用 [完整案例 SI 协议](new-workflow.md)，两种协议不可混合。

请求是UTF-8 JSON，根字段为 `schema`、`case`、可选 `study` 和 `assumptions`。`schema`固定为 `gear_ltca_request_v1`。未知字段、重复JSON键、非有限数、重复指定同一物理量均报错。

`case`沿用原内核的命名配置。`pair.pinion` 与 `pair.wheel`至少包含 `teeth`、`normal_module_m`、`face_width_m`。常用字段包括 `pressure_angle_rad`、带旋向的 `helix_angle_rad`、`profile_shift`、`internal` 和实际根／顶圆及有效形径。`pair`另可给 `center_distance_m`、`axial_offset_m`。

两轮材料分别用 `material_pinion`、`material_wheel`，含 `youngs_modulus_pa`、`poisson_ratio`。单工况给 `torque_n_m`、`misalignment_m`、`modification_pinion`、`modification_wheel`。参数修形支持 `lead_crown_m`、`profile_crown_m`、`tip_relief_m`等原数据类字段；原测量曲线／曲面／组合修形协议也保留。

离散设置放在 `case.phases`（每周期相位数）和 `case.strips`（每条接触线条带数），均为至少2的整数。`case.phase_offset`以基节周期计，默认0；不要用响应曲线拟合选择这个值。`case.refine_boundaries`（默认 `false`）仅适用于内置 `coupled`/`independent` 齿梁模式，可在受载与未受载边界自动二分局部条带。

单工况需检查两轴离散收敛时，可使用 `adaptive` 命令（或单工况请求内的顶层 `adaptive` 对象），字段白名单为 `space_levels`、`phase_levels`、`relative_tolerance`、`absolute_tolerances`；不得与 `study` 同时配置。

|输入字段后缀|含义|程序换算|
|---|---|---|
|`_n_per_mm`、`_n_per_um`|N/mm、N/μm|分别 ×1e3、×1e6 → `_n_per_m`，优先于长度后缀|
|`_m`|m|保持|
|`_mm`|mm|×1e-3 → `_m`|
|`_um`|μm|×1e-6 → `_m`|
|`_rad`|rad|保持|
|`_deg`|度|×π/180 → `_rad`|
|`_pa`|Pa|保持|
|`_mpa`|MPa|×1e6 → `_pa`|
|`_gpa`|GPa|×1e9 → `_pa`|

例如 `normal_module_mm=2.5` → `normal_module_m=0.0025`；`lead_crown_um=8` → `lead_crown_m=8e-6`。别名只改变单位，不能使内核不支持的字段变为支持。扭矩只用N·m，不能把N·mm直接填入 `torque_n_m`。

默认值由保留内核提供：压力角20°、直齿、零变位、外齿、零轴向错位；中心距按现有几何规则求得；材料E=210 GPa、ν=0.3；无修形与零失准；32相位、21条带，`elastic_mode=coupled`、`local_contact=true`，起采相位0。其他默认字段见实际输出的 `input.json`。这些默认值不表示实际设计已知条件；输入不足时先询问，或在用户接受后列入 `assumptions`。`run.json.defaulted_fields`保留缺省路径。

比较任务给出：

```json
{
  "study": {
    "designs": [
      {"name": "无鼓形", "modification_pinion": {"lead_crown_um": 0}},
      {"name": "8μm鼓形", "modification_pinion": {"lead_crown_um": 8}}
    ],
    "operating_points": [
      {"name": "80Nm", "torque_n_m": 80, "misalignment_um": 12}
    ]
  }
}
```

这个片段须与完整 `schema` 和 `case`组合。比较任务的 `case`不能再给扭矩、失准或小轮修形；大轮修形仍可在 `case`给定。候选名、工况名分别唯一，名称仅作标签。可给显式 `pressure_limit_mpa`／`pressure_limit_pa`，不提供时只按TE和压力做非支配比较。

`study.pressure_metric` 可为 `center` 或 `endpoint`，默认 `center` 并登记默认字段。`endpoint` 需要 `case.extended_contact_settings` 及其支持的ISO模式，运行时还检查每个相位的真实端点数组。所选指标同时控制压力上限、最坏工况、Pareto与报告；缺少端点数据时不会退回中心压力。原始 `summary.max_pressure_pa` 保留中心定义，所选值另存为 `run.json.cases[].selected_pressure_pa`。

`elastic_mode`保留 `coupled`、`independent`、`iso`、`iso_love`。ISO相关输入、局部参照深度及齿顶延伸仍按原内核协议；不得擅自补造名义载荷因子。Python外部柔度和间隙回调不能由纯JSON重现，因此本Skill首版入口不接受回调代码。

## 轴系耦合

为两根轴分别填写 `case.shaft_system.pinion` 和 `case.shaft_system.wheel`。参考[可运行示例](../assets/shaft_bearing_case.json)。

- `segments` 由轴首沿共同的 +z 方向排列。每段填写实心圆截面的 `length_m`、`diameter_m`，可选 `material`，缺省采用内核钢材参数。
- `gear_node` 为齿宽中心对应的安装节点，`torque_node` 为扭矩端的角度参考节点。零基编号，轴首为 0，齿轮或支承位于轴段中间时在该处划分轴段。
- `bearings` 每项含 `node` 和 `stiffness_n_per_m=[kx,ky,kz]`。每根轴在每个径向方向至少有两个正刚度支承节点，并至少有一处正轴向刚度。零表示该方向不提供支承。
- 选 `coupled` 或 `independent`。独立给定的装配失准仍用 `misalignment_m`，轴系位移由内核自行反馈。比较任务共用 `case` 里的轴系配置。

开启耦合后，TE 参考两轴扭矩端，法向切线刚度包含轴系柔度。各相位的节点位移、转角和轴承反力在 `diagnostics.json` 的 `elasticity[].shaft_bearing` 中。条带法向位移在 `arrays.npz` 的 `shaft_normal_displacement_m` 中，按 `cell_offsets` 索引。模型采用实心阶梯轴、小变形及刚性箱体，范围见[独立内核说明](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA/blob/330b2e221a6ce45f6f5976e6ef72c4ccaf0e84e8/docs/shaft_bearing_coupling.md)。
