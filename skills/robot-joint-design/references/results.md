# 结果文件、指标含义与模型边界

## 输出目录结构

| 模式 | 关键输出文件 |
| --- | --- |
| 通用 | `inputs.json`、`run.json`（含内核与全部产物 SHA-256）、`report.md` |
| `analyze` | `calculation/summary.json`、`calculation/constraint_margins.json`、`calculation/planets.csv`、`calculation/case_NNN/{sun_planet,planet_ring}/planet_MM/arrays.npz`、`figures/01_joint_overview.{png,svg}`、`figures/02_contact_pressure_maps.{png,svg}` |
| `design` | `design/selection.json`、`design/candidates.csv`、`design/selected_input.json`、`design/selected_margins.json`、`design/assembly_envelope.json`、`design/selected_full/`、`figures/03_candidates_tradeoff.{png,svg}` 及入选方案总览与接触图 |
| `two-stage` | `calculation/two_stage.json` |
| `replay` | `replay.json`（`passed`、`differences`、`contact_arrays_checked`、`contact_arrays_passed`） |

## 关键指标与边界

- **行星均载系数（`maximum_load_share_factor`）**：反映各行星切向力分配不均程度；受路径间隙、销刚度与太阳轮径向浮动刚度影响。
- **局部接触压力（`maximum_contact_pressure_pa`）**：由太阳轮–行星轮和行星轮–内齿圈的周期 LTCA 条带中心 Hertz 压力取得，与标准名义接触应力分开解释。
- **输出扭转刚度（`minimum_output_torsional_stiffness_n_m_per_rad`）与角度预算（`maximum_angle_budget_rad`）**：小变形线弹性与静态双面回差/柔度包络，非实测迟滞曲线。
- **约束初筛（`configured_checks_pass`）**：仅针对明确配置了限值的判据；未配置限值或缺少评价输入的项目不计入通过。
- **模型限制**：当前面向固定内齿圈、零变位直齿、准静态线弹性 NGW 传动，不含斜齿轴向力、动力学冲击、润滑油膜温升细化及样机实测标定。数值 `replay` 通过仅证明同源码与同数值环境下的可复现性。
