# 输入协议与运行模式

所有公开输入采用 UTF-8 JSON 和 SI 单位：长度 `m`、角度 `rad`、力 `N`、扭矩 `N·m`、应力/压力 `Pa`、角速度 `rad/s`、角加速度 `rad/s²`、时间 `s`、温度 `K`、质量 `kg`。不根据数量级猜测单位。

## 1. 单级关节校核（`mode=analyze`）

必需根字段：`case_id`、`stage`、`duty_segments`、`load_sharing`、`mesh`、`support`、`bearings`、`motor`、`drive`、`thermal`、`precision`。可选字段：`label`、`design_limits`、`thermal_mode`、`planet_support`、`dc_bus`、`fatigue`。

- `stage`：`sun_teeth`、`planet_teeth`、`ring_teeth`、`planet_count`、`module_m`、`face_width_m`、`pressure_angle_rad`。固定内齿圈单级 NGW 须满足同心条件 `z_r = z_s + 2 z_p`、均布装配条件 `(z_s + z_r) / N` 为整数及相邻行星不干涉。
- `duty_segments`：任务工况数组，每项含 `label`、`duration_s`、`output_torque_n_m`、`output_speed_rad_s`、`output_acceleration_rad_s2`、`output_wrench`（6 分量）。
- `mesh`：接触离散与材料/修形/失准配置（`phases`、`strips` 等），内部调用本库统一登记的 `gear_contact` 内核。

完整可运行示例见 [dfki_pendulum_case.json](../assets/dfki_pendulum_case.json)。

## 2. 需求驱动选型（`mode=design`）

必需根字段：`design_id`、`search`、`package`、`analysis`、`rank_by`、`required_checks`、`maximum_evaluations`；可选 `source_notes`。

- `search`：目标速比 `target_ratio`、容差 `ratio_tolerance`、齿数搜索区间（`sun_teeth_range`、`planet_teeth_range`）、候选模数 `modules_m`、齿宽 `face_widths_m`、行星数 `planet_counts` 与压力角 `pressure_angle_rad`。
- `package`：外径与轴向总长上限、电机外廓、齿孔直径、最小壁厚、相邻行星最小顶隙与最小重合度等空间包络约束。
- `rank_by`：排序优先级（可选 `gear_blank_mass_kg`、`axial_stack_m`、`outer_diameter_m`、`ratio_error`）。

完整可运行示例见 [mn8014_design_requirements.json](../assets/mn8014_design_requirements.json)。

## 3. 双级 NGW 串联初算（`mode=two-stage`）

提供 `first`、`second`（或 `stages_A` 两级数组 + 可选 `assumptions`）以及 `motor_torque_n_m`，可选 `motor_speed_rad_s`、`first_efficiency`、`second_efficiency`。仅覆盖正向功流稳态传递（`torque * speed >= 0`）；反驱工况须单独建立效率模型。

示例见 [two_stage_ngw.json](../assets/two_stage_ngw.json)。
