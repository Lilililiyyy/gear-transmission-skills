# 弧齿锥齿轮整轮有限元接触分析

`examples/run_native_fe_case.py`将实际制造齿面、带孔整轮、TET4 网格、有限齿面相交、多齿接触平衡及结果归档串联起来。同一齿体分解可服务于多个压力网格和主动轮相位，各状态分别求解接触与有限转角外迭代。

随附 `spiral_17_47_relieved_native_fe_case.json` 为 17/47 弧齿副的单相位、三档压力网格案例，采用 30 μm 法向齿顶修缘、−64 N·m 主动轴扭矩、210 GPa 弹性模量和 0.3 泊松比，两轮孔壁固定。输入中的长度、角度、压力和扭矩分别使用 m、rad、Pa 和 N·m。

## 分阶段运行

从项目根目录运行，输出目录应为尚未存在的新目录。Windows 上建议使用较短的输出路径，例如 `D:/bevel/run1`，为归档子目录和临时文件预留路径长度。

```bash
python -m pip install ".[ltca,plots,render3d]"

# 读取输入，列出制造、相位、压力网格和局部加密计划
python examples/run_native_fe_case.py --through plan --output output/fe_plan

# 生成实际闭实体、网格及接触几何覆盖报告
python examples/run_native_fe_case.py --through templates --output output/fe_geometry
```

`--through` 支持 `plan`、`cad`、`mesh`、`templates`、`boundary-preflight` 和 `solve`。`templates` 阶段输出真实几何与完整面元覆盖情况，承载压力由 `solve` 阶段计算。

`--mesh-dir`可复用此前生成的两份网格 JSON。程序核对制造参数、齿坯、CAD 字节和局部加密区域的一致性；复用网格仍需与本次案例保持一致。

## 复用 CAD 与网格进行边界预检

已有模型和网格时，可直接核查一个指定相位。`--cad-archive-dir` 指向此前案例的 `cad/`，其中应保存 `model_archives.json`、双轮描述及相应 BRep。`--mesh-dir` 指向同一次案例的 `meshes/`。相位索引从 0 开始。

```bash
python examples/run_native_fe_case.py examples/spiral_17_47_relieved_native_fe_cycle9_case.json --through boundary-preflight --phase-index 4 --cad-archive-dir output/fe_geometry/cad --mesh-dir output/fe_geometry/meshes --output output/boundary_phase4
```

本阶段读取原 BRep 和已有 FE 网格，进行实际 CAD 查询、工作面边界绑定和投影交片分类。只执行几何预检，无需稀疏求解器。输出 `physical_boundary_edges.json` 保存每段 CAD 裁边与 FE 全局节点边的匹配依据。`preflight/<压力格名称>/phase_*.json` 保存原请求、完整格、已核实裁切格、物理外部、未决格和未检查格的分类。`boundary_preflight_summary.json` 绑定 CAD、网格和逐相报告的 SHA256。

CAD 格心和四角只用于筛选裁切候选。即使五个探针均位于面外，也只记作探针级证据。外邻格仍以实际 FE 投影和相邻的已核实裁边判定。自动扫描范围是原请求、明确裁切候选及其直接邻格，报告另列非必查的未知格和未检查格。

CAD 裁边的整段误差上界过宽时，程序按参数划分小段，用正权样条的控制点凸包重新约束到原 FE 有限弦段的距离。分段上界仍须通过原公差，边匹配仍须满足唯一性及 CAD 参数区间互斥。

若报告显示实际弦差超限，可为 `boundary-preflight` 逐条指定需加密的边。以下四个参数为轮成员、物理齿偏移和原整轮网格的两个全局节点号。示例节点号用于展示命令格式，运行时请从本次报告选取实际边。

```bash
python examples/run_native_fe_case.py examples/spiral_17_47_relieved_native_fe_cycle9_case.json --through boundary-preflight --phase-index 4 --cad-archive-dir output/fe_geometry/cad --mesh-dir output/fe_geometry/meshes --bisect-cad-edge pinion -1 11 612 --output output/boundary_refined_phase4
```

可重复提供 `--bisect-cad-edge`。程序在对应的真实 CAD 裁边上取该边参数区间的中点，协调拆分共用该 FE 边的四面体和外边界三角形，并将结果写入 `<输出目录>/refined_meshes/`。预检使用加密后的网格复核裁边与投影。后续求解可在独立输出目录中以 `--mesh-dir` 指向 `refined_meshes/`。

只有通过严格预检的相位才在 `boundary_templates/` 生成接触模板。若相位仍有影响求解的未决格，退出码为 1，未决格保留在报告中。几何预检会读取整个现有 FE 网格，内存随原网格大小和所选工作面而变化。建议从单相位开始。

已有档案的实际求解可在 `--through solve` 命令加 `--auto-physical-boundaries`、`--cad-archive-dir` 和 `--mesh-dir`。程序会先执行相同预检，再将通过的模板交给[部分面元求解](native_partial_cells.md)。

### 17/47 弧齿副的两相位验证

对相同的 593.023 μm × 50 μm 压力网格依次验证角度 0°、+2.647°，即九相位案例的索引 4、5。使用原 0.8 μm 端点容差和 2 μm 弦差容差，按实际 CAD 参数区间对小轮的 8 条超差开边各二分一次，新增 8 个节点和 12 个四面体。重新从整轮四面体核实小轮的单邻接边界，并在认证后的网格上检查投影和交片。

| 小轮转角 | 原完整请求格通过 | 新增裁切格通过 | 必查未决格 | 求解模板 |
| ---: | ---: | ---: | ---: | --- |
| 0° | 6,678 / 6,678 | 473 / 473 | 0 | 已生成 |
| +2.647° | 6,820 / 6,820 | 429 / 429 | 0 | 已生成 |

在预检模板上逐齿构造原生 FE 载荷算子 `W`，将每格的单位平面合力分配到两轮节点。两个相位的 7,151 和 7,249 个载荷列均与请求格逐一对应。算子有效积分面积与初始预检面积的最大相对差小于 6×10⁻¹⁶。单位平面合力沿共同投影法向在小轮和大轮上的分量分别为 −1 N 和 +1 N，最大绝对差小于 6×10⁻¹⁶ N。这两项差值用来核查载荷映射的一致性。

大轮按各相位的参考受载角作有限转动后，重新计算投影与交片，两相位的行列索引和裁切类别保持一致。[逐齿验证数据](../examples/results/relieved_contact/clipped_operator_validation.json)保存压力格步长、两轮角度和载荷列数。不同网格生成条件下的节点号可能变化，选边应以各自预检收据为准。

使用加密网格在 −64 N·m 小轮扭矩下求解。两个相位均通过案例设定的 1 μm 交片顶点穿入门限，有限转角复查未丢失已认证的外域格。接触斑位于齿面内部，两个相位的裁切格实际承载数均为 0。裁切格实际受载由单独的 [TET4 验证案例](native_partial_cells.md)检验。

| 小轮转角 | P0 峰值压力 (GPa) | 总受载传动误差 (μrad) | 从动轴切线扭转刚度 (kN·m/rad) | 参考平面承载面积 (mm²) |
| ---: | ---: | ---: | ---: | ---: |
| 0° | 1.069 | −669.184 | 291.371 | 4.270 |
| +2.647° | 2.215 | −664.985 | 292.540 | 4.062 |

总受载传动误差由受载从动轮角与齿数比乘主动轮角之和定义。两点结果代表指定压力网格和相位，压力峰值的空间收敛及周期最大值仍待验证。[原始单位结果及独立响应复核摘要](../examples/results/relieved_contact/clipped_full_gear_validation.json)

### 长向压力格敏感性

在主动轮 +2.647059°（九相位案例索引 5），保持 CAD、两轮四面体网格、30 μm 齿顶修缘、材料、固定孔壁及 −64 N·m 扭矩不变。仅将长向压力格步长减半，两个离散均覆盖同一 25.5 mm × 4.15 mm 参考平面窗口。各格的 P0 压力为该格投影法向合力除以有效投影面积。

| 物理量 | 593.023 μm × 50 μm | 296.512 μm × 50 μm |
| --- | ---: | ---: |
| 原始 P0 峰值压力 (GPa) | 2.215 | 2.306 |
| 原粗格尺度下的峰值压力 (GPa) | 2.215 | 2.195 |
| 承载区投影面积 (mm²) | 4.062 | 4.033 |
| 原始 P0 压力 ≥ 1.5 GPa 的投影面积 (mm²) | 0.119 | 0.089 |
| 平面法向合力 (N) | 2849.7842 | 2849.7825 |
| 总受载传动误差 (μrad) | −664.985 | −664.839 |
| 从动轴切线扭转刚度 (kN·m/rad) | 292.540 | 290.587 |

粗细档的峰值位于同一齿对（物理齿偏移 −1）和同一粗格。细档对原粗格求子格合力之和，再除以有效投影面积之和，比较共同覆盖域内的同尺度压力。两档在共同覆盖域外排除的承载力均为 0 N。原始峰压升高 4.10%，同尺度峰压降低 0.89%，原始 P0 压力 ≥ 1.5 GPa 的面积减小 25%。本结果给出单相位的一向压力离散敏感性，双向空间收敛和周期最大值需另行验证。[SI 数据](../examples/results/relieved_contact/pressure_grid_x2_validation.json)

两档均通过独立节点响应与压力合力复核。细档复算了 14,371 个压力格的 603,200 个积分交片，两轮自由节点的最大相对平衡残差为 2.59×10⁻¹¹。

复算时，在 `examples/` 内复制 [`spiral_17_47_relieved_native_fe_cycle9_case.json`](../examples/spiral_17_47_relieved_native_fe_cycle9_case.json)，将唯一一档 `pressure_grids[0].spacing_m` 设为 `[0.00029651162790697675, 0.00005]`，档名改为 `grid297x50um`。按下节的 `--through solve` 命令传入新案例路径和新输出目录，添加 `--phase-index 5`、`--auto-physical-boundaries`，以 `--cad-archive-dir` 和 `--mesh-dir` 复用两相位验证的 CAD 及同一双轮网格。求解完成后，使用[独立响应审核](native_fe_postprocessing.md)并指定 `--phase-indices 5`。

### 窄向压力格敏感性

同一相位和同一四面体网格上，分别将长向与窄向的压力格步长减半。以下压力为未平滑的原 P0 格均值。粗格尺度的峰值仍用共同覆盖域内的合力与有效面积重算。

| 物理量 | 原档 593.023 × 50 μm | 长向二分 296.512 × 50 μm | 窄向二分 593.023 × 25 μm |
| --- | ---: | ---: | ---: |
| 原始 P0 峰值压力 (GPa) | 2.215 | 2.306 | 2.908 |
| 原粗格尺度下的峰值压力 (GPa) | 2.215 | 2.195 | 2.079 |
| 承载区投影面积 (mm²) | 4.062 | 4.033 | 3.528 |
| 原始 P0 压力 ≥ 1.5 GPa 的投影面积 (mm²) | 0.119 | 0.089 | 0.356 |
| 平面法向合力 (N) | 2849.7842 | 2849.7825 | 2849.7824 |
| 总受载传动误差 (μrad) | −664.985 | −664.839 | −664.995 |
| 从动轴切线扭转刚度 (kN·m/rad) | 292.540 | 290.587 | 292.357 |

窄向二分使原始峰值升高 31.30%，同尺度峰值降低 6.14%，承载投影面积减少 13.14%。同一粗格内，最高压细格为 2.908 GPa，其相邻子格为零，两格汇总为 1.454 GPa。达到 1.5 GPa 的原始格投影面积增至原来的三倍，统一到粗格尺度后仍为 0.119 mm²。合力变化不足 0.002 N，刚度降低 0.063%。该相位的局部压力对窄向离散更敏感，仍需检验压力格联合细化、体网格和周期相位采样。[窄向验证数据](../examples/results/relieved_contact/pressure_grid_narrow_validation.json)

窄向复算沿用上面的相位 5 和原体网格，将 `pressure_grids[0]` 的 `name` 改为 `grid593x25um`，`spacing_m` 改为 `[0.0005930232558139535, 0.000025]`。求解使用 `--assembly-batch-elements 400000`。刚度材料、单元和约束均一致，分批合并改变共享自由度贡献的浮点求和顺序。

窄向档独立复核 14,457 个压力格和 788,816 个积分交片，两轮自由节点平衡的最大相对残差约 2.39×10⁻¹¹。

在同一案例的 0° 相位，长向与窄向均加密至 150 × 37.727 μm。基准与加密档的原始压力、守恒连续图、独立响应复核结果及逐齿数据见[代表相位压力格验证](contact_grid_refinement.md)。

## 计算承载接触

大型算例提供可选 oneMKL PARDISO_64 求解器，当前验证运行库版本为 2025.2。程序使用调用者指定的数值库路径和缓存目录。项目只分发 Python 源码。

以下路径占位符由使用者替换，`output/fe_solve`和缓存目录均须为新目录：

```bash
python examples/run_native_fe_case.py --through solve --output output/fe_solve \
  --sparse-solver pardiso64-ooc --mkl-runtime /path/to/mkl_runtime \
  --ooc-cache-root /path/to/new_ssd_cache \
  --pinion-ooc-core-mib 4096 --wheel-ooc-core-mib 8192 \
  --factor-threads 4 --ooc-maximum-process-rss-gib 40 \
  --ooc-minimum-available-gib 10 --ooc-minimum-free-disk-gib 40
```

该命令采用 Bash 换行符；PowerShell 可合并为一行执行。core 参数约束每体盘外分解的内部工作内存，进程限额覆盖整个 Python 进程。资源门控在数值调用边界检查，实际峰值仍应由运行环境监测。缓存适合放在本地 SSD，计算结果保存在`--output`指定目录。

可加 `--assembly-batch-elements 400000`，按每批四十万个四面体单元组装刚度。两种组装使用相同单元、材料和约束，分批时共享自由度的浮点求和顺序可能变化。实际批量写入工作流输入，复算时可按原档案指定。

较小的输入可选择`--sparse-solver scipy`，使用 SciPy SuperLU。实际齿轮的精细三维网格具有较高内存需求，应按所选网格和求解器配置资源。

## 结果与压力图

`levels/<压力网格名称>/distributed_fe_summary.json`是各压力网格的结果入口。每个接受状态保存原压力、总受载传动误差、从动轴切线刚度、齿对分载、实际节点力与位移、原载荷算子以及模型档案。默认使用紧凑数值响应归档；`--include-body-fields`可额外在状态中保留完整节点字段。

完成求解后，可独立运行[接触结果审核与图源导出](native_fe_postprocessing.md)，复核原刚度方程、力和能量，并基于本态位移与受载角审核完整齿面。认证零压域采用蓝色，未认证域保留未知掩码。图源保存原 P0 求解量及守恒 P1 连续显示场。

### 同网格无载相切与传动误差

使用受载档案的原 CAD、原 FE 网格和同一安装零位。主动轮固定在指定相位，从动轮绕自身轴作有限刚体转动。每个试探姿态在指定齿对的完整工作面上求两侧投影三角的交集，以交集顶点求仿射间隙的最小值。沿该工作侧的加载方向查找局部开离和穿入端点，取通过间隙容差的开离侧，从而得到无载从动轮角 `φ₀`。这一步只求几何，包含无压力请求但仍在输入齿对集合中的工作面。

`TE₀ = φ₀ + (z₁/z₂)α` 为无载几何 TE，`TE_elastic = φ_loaded − φ₀` 为受载弹性 TE。输出分别记录两端间隙、控制齿对、首触见证的位置及其到工作面开边的距离。结果适用于指定相位、安装姿态和有限元工作面。全轮实体干涉及无载几何的空间和相位收敛需要独立验证。

```bash
python examples/run_native_fe_tangency.py output/fe_solve/levels/grid593x50um/distributed_fe_summary.json --phase-indices 4 5 --output output/fe_tangency
```

输入为含已接受相位的整轮 FE 汇总，附档须包含绑定的 CAD 模型与原体网格。相位索引沿用原案例，输出目录须为新目录。长度、转角和传动误差都采用 SI 单位。

在 −64 N·m 的 17/47 案例中，两个相位均检查物理齿偏移 −2 至 +2 上的小轮、大轮工作面。首触见证到任一工作面开边的距离均超过 1.6 mm，开离侧最小间隙低于 0.064 nm。下表采用从动轮转角的符号约定。

| 主动轮相位 | 首触齿对偏移 | 无载几何 TE (μrad) | 受载弹性 TE (μrad) | 总受载 TE (μrad) |
| ---: | ---: | ---: | ---: | ---: |
| 0° | 0 | −0.327 | −668.857 | −669.184 |
| +2.647° | −1 | 4.127 | −669.112 | −664.985 |

[SI 数据与首触见证](../examples/results/relieved_contact/native_fe_tangency_validation.json)包含原档案哈希、每齿最小间隙、首触位置和由原 FE 节点独立复算的开闭端点。间隙容差衡量同一离散网格的首触求解，也需另行验证无载几何的网格误差。

## 多相位与精度研究

自定义案例可指定主动轮角列表、物理齿窗口、压力网格列表、材料、扭矩及求解门限。完整周期应覆盖一个主动齿距，包含重复端点，并使局部网格加密区域覆盖全部实际相位。区域文件中的相位来源与覆盖范围会被核对。

三档压力网格用于空间精度研究。周期最大压力需要完整周期的逐态接受结果和完整齿面证据，随后还需进行相位加密比较。程序分别保存原求解验收、独立响应审核、材料域覆盖、空间收敛与相位收敛状态。

当前完整工作面相交和有限转角外迭代案例入口适用于弧齿锥齿轮。直齿已有几何、工程根连接、标准强度、理想齿面 TCA 及既有 FE 接口；直齿刀具展成齿根与完整工作面接触链属于后续扩展。
