# 17/47 弧齿锥齿轮代表相位压力格验证

| [English](#english) |

案例沿用 30 μm 齿顶修缘、−64 N·m 主动轮扭矩、210 GPa 弹性模量和 0.3 泊松比。半解析法在 +2.647059° 求解实际齿面的局部接触，整轮有限元在 0° 求解固定孔壁下的接触。每种方法在自己的相位和投影窗口内对照两档压力格。

| 方法 | 压力格距（μm） | 格数 y × x | 承载格 | 峰压（GPa） | 投影承载面积（mm²） | 法向合力（N） |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 半解析，基准 | 100 × 25 | 202 × 202 | 1847 | 1.073132 | 4.617500 | 2832.271084 |
| 半解析，加密 | 50 × 12.5 | 404 × 404 | 7301 | 1.072256 | 4.563125 | 2832.271237 |
| 整轮 FE，基准 | 593.023 × 50 | 83 × 43 | 144 | 1.069061 | 4.269767 | 2848.424633 |
| 整轮 FE，加密 | 150 × 37.727 | 110 × 170 | 729 | 1.252723 | 4.125477 | 2848.416555 |

## 结果与读图

- 半解析的峰压变化 −0.082%，投影承载面积变化 −1.18%。加密后的两处接触斑均连通，沿各自压力加权短轴约宽 0.56 mm 和 0.39 mm。
- FE 两档共用两轮体网格及 25.5 × 4.15 mm 投影窗口。加密档以预检过的近似从动轮受载姿态作为几何初值。原接触解重新计算，并通过独立节点平衡、载荷映射与能量复核。峰压上升 17.18%，投影承载面积下降 3.38%，总法向合力变化 −0.00808 N。两齿对的承载区各保持一个连通斑。局部压力分布仍对压力格敏感，需联合细化近表层体网格核查峰压和条带。
- 图中 x、y 为局部参考平面的长向和窄向位置，单位 mm。零压采用蓝色，高压采用红色，灰色为未核实或未求解区域。白色在 FE 图中表示已核实的物理外域。连续图按真实比例显示，并在原压力格中心做分片线性插值，保留每个承载齿对的峰压和法向合力。原始 P0 图绘制分片常值格均压，窄向放大以辨认格间压力变化。

![半解析方法加密后的瞬时接触斑](../examples/results/contact_grid_refinement/zh/halfspace_pressure.png)

[有限元连续云图](../examples/results/contact_grid_refinement/zh/fe_pressure.png) · [有限元原始格均压图](../examples/results/contact_grid_refinement/zh/fe_pressure_p0.png) · [有限元完整计算窗口](../examples/results/contact_grid_refinement/zh/fe_pressure_window.png)

## 数据与复核

从仓库根目录安装 `.[plots]` 后运行以下命令。脚本从公开 SI 数组重算各档峰压、受载面积、合力和承载格数，并与摘要对照。

```sh
python examples/check_contact_grid_refinement.py
```

每个二维字段按 `[y,x]` 排列。键按方法、分辨率档和齿对组织，例如 `fe_refined_tooth_minus1_pressure_pa`。坐标边界用 m，压力用 Pa，有效投影面积用 m²，法向力用 N。每格法向力等于格均压乘该格有效面积。以 `valid` 判断求解覆盖，以 `active` 判断承载。FE 的 `known` 包括已求解格和已核实外域格。此次加密验证覆盖两个代表性瞬时相位。整周期最大压力图及其相位插值方法见[接触压力显示](contact_pressure_display.md)。

[SI 压力源](../examples/results/contact_grid_refinement/data/pressure_grid_SI.npz) · [工况与结果摘要](../examples/results/contact_grid_refinement/data/summary.json)

### 重新求解

半解析与整轮有限元加密输入均随仓库提供。使用 `.[surface]` 可重算 +2.647059° 的半解析状态。以下 FE 命令只校验 0° 相位输入并列出计划，完整求解的 CAD、网格、盘外求解配置与独立复核见[整轮 FE 案例](native_fe_case.md#计算承载接触)。对照用的体网格应与原基准相同。自行重新划分体网格时，应记录网格变化再解释局部峰压。

```sh
python examples/run_surface_contact.py examples/spiral_17_47_relieved_surface_refined_pressure_case.json --output output/fine_halfspace
python examples/run_native_fe_case.py examples/spiral_17_47_relieved_native_fe_refined_pressure_case.json --through plan --output output/fine_fe_plan
```

## English

Both studies use the 17/47 spiral bevel pair with 30 μm tip relief, −64 N·m pinion torque, Young’s modulus of 210 GPa and Poisson’s ratio of 0.30. The semi-analytical method solves local contact on the manufactured surfaces at +2.647059°. The full-gear FE method solves the 0° phase with both bore walls fixed. Each method compares two pressure grids at its own phase and in its own projection window. The table above reports cell counts, raw peak pressure, projected loaded area and plane-normal resultant.

- The semi-analytical peak changes by −0.082% and the projected loaded area by −1.18%. Both refined patches are connected, with pressure-weighted minor-axis widths of approximately 0.56 and 0.39 mm.
- The two FE results use the same volume mesh on each member and the same 25.5 × 4.15 mm projection window. The refined solve starts from a prechecked follower pose near the loaded equilibrium. It solves the contact problem afresh and passes independent checks of nodal balance, load mapping and energy. Peak pressure rises by 17.18%, projected loaded area falls by 3.38%, and the normal resultant changes by −0.00808 N. Each loaded tooth pair retains one connected patch. Local pressures remain sensitive to grid spacing. Simultaneous refinement of the near-surface volume mesh and pressure cells is needed to assess the peaks and striations.
- Plot coordinates x and y are the longitudinal and transverse positions in the local reference plane, in mm. Blue denotes zero pressure, red high pressure and gray an unverified or unsolved region. White denotes verified exterior in the FE plots. The continuous plots use equal axes and piecewise linear interpolation through the original pressure cell centers, preserving each loaded tooth pair’s peak and normal resultant. The raw P0 figure shows piecewise constant cell means with an enlarged transverse axis.

![Refined instantaneous semi-analytical contact pressure](../examples/results/contact_grid_refinement/en/halfspace_pressure.png)

[Continuous FE plots](../examples/results/contact_grid_refinement/en/fe_pressure.png) · [Raw FE cell means](../examples/results/contact_grid_refinement/en/fe_pressure_p0.png) · [Full FE calculation window](../examples/results/contact_grid_refinement/en/fe_pressure_window.png)

Install `.[plots]` and run `python examples/check_contact_grid_refinement.py` from the repository root to recompute each run’s peak, loaded area, force and loaded cell count from the supplied arrays. The two-dimensional arrays are indexed by `[y,x]`. Keys identify the method, grid level and tooth pair, as in `fe_refined_tooth_minus1_pressure_pa`. Grid edges are in m, pressure in Pa, effective projected area in m² and normal force in N. Cell force is its mean pressure times effective projected area. The `valid` mask identifies solved coverage and `active` identifies loaded cells. For FE, `known` includes solved cells and verified exterior cells. This refinement study covers two representative instantaneous phases. See [pressure display](contact_pressure_display.md#english) for the separate cycle-maximum plots and their phase interpolation.

[SI pressure arrays](../examples/results/contact_grid_refinement/data/pressure_grid_SI.npz) · [Case and results summary](../examples/results/contact_grid_refinement/data/summary.json)

The commands above use the shipped refined inputs. Install `.[surface]` to solve the semi-analytical state at +2.647059°. The FE command validates the 0° input and writes the plan. Follow the [full-gear FE case guide](native_fe_case.md#计算承载接触) for the CAD, mesh, out-of-core solver and independent response checks. Reuse the baseline volume mesh for a matched comparison and record any remeshing when assessing local peaks.
