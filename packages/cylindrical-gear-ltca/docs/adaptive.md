# 自适应离散与局部边界加密

这是在现有准静态重建计算内核上新写的离散控制和验证功能。固定网格的默认求解方式保持不变。

## 计算与复算

在仓库根目录运行，指定新的结果目录。

```bash
python -B -m gear_contact examples/spur_case.json --adaptive examples/adaptive_settings.json --output output/spur_adaptive --require-convergence
```

先看 `report.md`。每轮分别列出条带与相位两组相邻级的变化。若需要用同一组参数重算整个研究，可以直接读取归档。

```python
import json
from pathlib import Path
from gear_contact import analyze_adaptive_config, export_adaptive

root = Path("output/spur_adaptive")
config = json.loads((root/"final/input.json").read_text(encoding="utf-8"))
settings = json.loads((root/"settings.json").read_text(encoding="utf-8"))
study = analyze_adaptive_config(config, **settings)
export_adaptive(study, "output/spur_replay")
print(study.passed, study.report["selected"])
```

- `study.result` 是最终网格上的实际解，可按普通 `AnalysisResult` 使用。`final/` 沿用原有 SI 输入、数组、平衡诊断和频谱协议。单独复算这一级可调用 `analyze_config(config)`。
- `study.json` 的 `samples` 保存每个实际求解配置的六项指标、力平衡与互补残差、极值位置和计算成本。`rounds` 保留全部轮次。极值取首次出现的位置，相位从零编号，物理相位单位为基节周期。端点的 `index_in_phase` 指向本相位端点序列，不能当作中心条带索引。
- `manifest.json` 对研究文件和最终解清单记录 SHA-256。中间级只保存统计量，要逐级复查原数组可用 `examples/check_convergence_matrix.py`。外部回调仍需自行提供，不能通过 JSON 恢复。
- 级数用尽仍未满足判据时，`passed` 为假，`status` 为 `levels_exhausted`。命令带 `--require-convergence` 时保留结果并返回 2。输入错误或求解失败时不会给出通过结论。

## 两个方向如何加密

`analyze_adaptive(pair, torque_n_m=80, space_levels=[11, 21, 41, 81], phase_levels=[8, 16, 32, 64])` 接受原 `analyze_pair` 的材料、修形、支承与边界选项。每轴至少三个严格递增的整数，最小值为 2。直接调用时每轴的初值和级数二选一。通过配置调用时，显式级数覆盖配置中对应的 `strips` 或 `phases`。

省略级数时，从给定初值生成五级。条带数按 2n−1 递推，相位数按 2n 递推。初值也省略时从 11 条带、8 相位开始。已有高分辨率输入建议显式指定级数，避免不必要的大规模计算。

第一轮取各轴前三档。以 41 条带、32 相位为例，固定 32 相位比较 11、21、41 条带，固定 41 条带比较 8、16、32 相位，共求解五组不同的配置。只推进未通过且尚有下一档的方向。每轮在共同终点重新核对两个方向，完全相同的配置复用指标。起采相位不变，保持完整周期均匀采样，避免破坏现有频谱和周期均值定义。

对每个可用指标要求 `|细级 − 粗级| ≤ 绝对容差 + 相对容差 × |细级|`。默认相对容差为 0.02。可用 `absolute_tolerances` 按下表字段覆盖正绝对容差。

| 指标 | 字段 | 默认绝对容差 |
| --- | --- | --- |
| 法向传动误差峰峰值 | `te_peak_to_peak_m` | 1e-10 m |
| 平均法向切线刚度 | `mean_mesh_stiffness_n_per_m` | 100 N/m |
| 中心峰压 | `max_center_pressure_pa` | 1e4 Pa |
| 独立端点峰压 | `max_endpoint_pressure_pa` | 1e4 Pa |
| 最大线载 | `max_line_load_n_per_m` | 1 N/m |
| 平均受载线长 | `mean_active_contact_length_m` | 1e-8 m |

受载长度按各相位活动条带的实际线长求和后取周期均值。普通齿梁没有独立端点压力，保留空值。延伸接触必须有完整端点数据。

自适应通过要求最后一轮两个方向各有连续两次相邻变化通过；固定矩阵要求指定的所有相邻级通过。两种结果应分开记录。即使指标变化小于阈值，仍可能漏掉窄峰或接触区切换。相位极值位置是诊断信息，不参与六项判定。这里没有建立连续解误差上界，也没有进行实物试验验证。

## 局部条带二分

齿梁工况可在输入中增加 `"refine_boundaries": true`，也可在 `analyze_pair` 或 `analyze_adaptive` 中传入同名布尔参数。两种加密方式可以独立使用。

每相位先解均匀网格。在每个齿对内部选择活动与非活动条带交界两侧的单元，以及有载接触线的受载首末单元。选中的父条带二分一次，子条带各占一半线长，轴向坐标为父中心加减四分之一轴向宽度。重新计算展长、曲率、间隙、柔度与接触响应。几何不跨越原有交线边界。启用阶梯轴时同步更新投影与支承反力。粗网格完全漏检的孤立承载区仍可能漏检，必要时提高初始分辨率。

只支持内置 `independent` 和 `coupled` 齿梁。ISO、Love、延伸接触及外部柔度回调可采用双轴整体加密，不能启用局部二分。边界间隙回调可能被重复调用，需要支持不同的条带数并保持相同输入下结果一致。

```bash
python -B examples/compare_boundary_refinement.py examples/spur_case.json --output output/spur_compare
```

该对照保持 32 相位和工况不变，比较每线 21 条带、21 条带加局部二分、全线 42 条带。一次实算中，三种网格最终分别有 1155、1324、2310 个单元。局部方案额外试算 1155 个父单元。以 42 条带为对照，局部二分使平均受载线长的相对差从 0.772% 降至 0.119%，中心峰压的相对差从 0.0018% 增至 0.0128%。全线二分也有离散误差，应按具体指标判断收益。计时包含试算，受设备和并发负载影响。

## 高分辨率工况复核

针对此前在 41→81 条带未达标的三项敏感工况，保持默认容差（相对 2% 加表列默认绝对容差）且不启用局部二分，采用 `space_levels=[41, 81, 161, 321]` 与 `phase_levels=[16, 32, 64]` 进行双轴自适应复核：

- `low_load`：28/56 外直齿（模数 2.5 mm、齿宽 25 mm、压力角 20°），`coupled` 齿梁加局部 Hertz 接触，小轮组合修形（齿向鼓形 8 μm、齿顶修缘 6 μm、齿根修缘 3 μm），低载 0.8 N·m（普通齿梁无独立端点压力）。
- `edge_misalignment`：28/56 外直齿（模数 2.5 mm、齿宽 25 mm、压力角 20°），`coupled` 齿梁加局部 Hertz 接触，小轮齿向鼓形 8 μm、齿宽失准 100 μm，80 N·m（全周期 64 相位均出现左端边缘承载，无独立端点压力）。
- `iso_love_18_77`：18/77 外斜齿（模数 2 mm、齿宽 24 mm、压力角 22.5°、螺旋角 ±23.5°），`iso_love` 弹性模型加齿顶延伸接触，沿用案例复合修形、起采相位（0.036931）及 2.536165 N·m LTCA 目标扭矩（名义小轮扭矩 1.718873 N·m，含独立中心与端点压力）。

三案在第一轮固定 64 相位的 41→81 条带均超限（`low_load` 平均刚度 3.127%、平均受载线长 4.475%；`edge_misalignment` 最大线载 2.684%；`iso_love_18_77` 法向 TE 峰峰值 6.938%），而固定 161 条带的 16/32/64 相位均通过。算法仅推进条带轴至第二轮共同终点（321 条带、64 相位）。三案每案实际求解 8 组唯一离散配置，全部通过原数组平衡、互补、虚功与 Hertz 积分校核；终点 `final/arrays.npz` 复算指标与 `study.json` 一致，三案在共同终点均满足末三级相邻变化判据（`passed=True`）。

### 条带相邻级相对变化（固定 64 相位）

| 工况 | 相邻级 | TE 峰峰值 | 平均刚度 | 中心峰压 | 端点峰压 | 最大线载 | 平均受载线长 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `low_load` | 81 → 161 | 0.133% | 1.074% | 0.019% | — | 0.032% | 1.546% |
| `low_load` | 161 → 321 | 0.076% | 0.644% | 0.017% | — | 0.030% | 0.917% |
| `edge_misalignment` | 81 → 161 | 0.024% | 0.109% | 1.035% | — | 1.416% | 0.117% |
| `edge_misalignment` | 161 → 321 | 0.0027% | 0.041% | 0.531% | — | 0.728% | 0.059% |
| `iso_love_18_77` | 81 → 161 | 1.590% | 0.314% | 0.293% | 0.284% | 0.679% | 0.132% |
| `iso_love_18_77` | 161 → 321 | 1.134% | 0.316% | 0.258% | 0.257% | 0.617% | 0.127% |

三案在 81→161 与 161→321 两级均低于 2% 门槛，主导项分别对应低载下的平均受载线长与平均刚度、强失准下的边缘最大线载与中心峰压，以及 18/77 工况量级约 0.032 μm 的法向 TE 峰峰值。161→321 的最大差值与允许容差之比分别为 0.458、0.364 和 0.491。

### 相位复核情况（固定 321 条带）

| 工况 | 相邻级 | TE 峰峰值 | 平均刚度 | 中心峰压 | 端点峰压 | 最大线载 | 平均受载线长 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `low_load` | 16 → 32 | 1.325% | 1.099% | 0.254% | — | 0.0099% | 1.159% |
| `low_load` | 32 → 64 | 0.806% | 0.602% | 0.621% | — | 0.0051% | 0.626% |
| `edge_misalignment` | 16 → 32 | 0.644% | 0.759% | 0% | — | 0% | 1.076% |
| `edge_misalignment` | 32 → 64 | 0.090% | 0.019% | 0% | — | 0% | 0.033% |
| `iso_love_18_77` | 16 → 32 | 0.564% | 0.085% | 0.010% | 0.011% | 0% | 0.086% |
| `iso_love_18_77` | 32 → 64 | 0% | 0.0063% | 0.0018% | 0.0015% | 0% | 0.0058% |

固定 321 条带下，三案 16→32 与 32→64 两对相位相邻级全部通过，32→64 的最大差值与允许容差之比分别为 0.390、0.045 和 0.0031。其中 `edge_misalignment` 的中心峰压与最大线载峰值相位（0.5 与 0.375）以及 `iso_love_18_77` 的最大线载峰值与 32/64 相位 TE 极值点在加倍采样中保持重合，故对应变化为 0%；`low_load` 中心峰压在 32→64 略高于 16→32，源于更密相位采到更接近峰值的啮合位置，仍远低于 2% 门槛。

### 复算脚本与结论边界

在仓库根目录执行以下代码可按独立目录复算三案（运行前确保目标子目录尚不存在或为空）：

```python
from pathlib import Path
from examples.check_convergence_matrix import case_config
from gear_contact import analyze_adaptive_config, export_adaptive

root = Path("output/adaptive_high_res")
for case_id in ("low_load", "edge_misalignment", "iso_love_18_77"):
    study = analyze_adaptive_config(
        case_config(case_id),
        space_levels=[41, 81, 161, 321],
        phase_levels=[16, 32, 64],
    )
    export_adaptive(study, root / case_id)
    print(case_id, study.passed, study.report["selected"])
```

完整 321 条带复算耗时约数分钟量级；若仅检查调用路径，可临时改用小级数（如 `space_levels=[3, 5, 7]`、`phase_levels=[2, 4, 8]`），其输出不作为收敛结论。

上述通过仅针对所列三案在 81/161/321 条带与 16/32/64 相位采样下的末三级相邻变化，41→81 阶段仍超出默认门槛，与要求全部相邻级通过的固定矩阵口径不同。强失准边缘线载与中心峰压在加密至 321 条带时仍呈小幅上升趋势，18/77 的 TE 峰峰值在 161→321 仍有 1.134% 变化。该复核不表示全部工况或全参数域均已收敛，也不构成连续解误差上界、与外部软件等价性或物理试验验证。
