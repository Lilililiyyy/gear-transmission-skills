# 真实 FE 工作面边界的部分面元接触

压力矩形在齿面边缘可能只有一部分同时落在两轮的实际 FE 工作面上。已声明并核实的边界格可按共同覆盖的交片积分，每格保留一个 P0 常压力未知量。默认仍使用完整格分支，原有输入可直接复算。

## 运行小模型

安装绘图组中的 NumPy、SciPy 和 Shapely 即可运行。示例通过两个实际 TET4 实体的独立稠密方程对照求解，合计 384 节点、1176 个四面体。

```sh
python -m pip install -e ".[plots]"
python examples/validate_native_contact.py --partial-boundary --output output/partial_boundary.json
```

工作面边缘位于压力格名义中心内侧，两处裁切格实际承载，覆盖率约为 38.75%。输出包括有效面积、原压力与合力、从动轴切线刚度、位姿更新与片顶点间隙检查，以及独立的节点力、扭矩和能量对照。

## 接入计算

```python
from bevel_gear.native_fe_contact import solve_native_fe_contact

answer = solve_native_fe_contact(
    prepared, geometry_template, compact_facets=compact_facets,
    allow_partial_cells=True, include_body_fields=True,
)
```

除[原生求解参数](api.md)外，为需要裁切的 `geometry_template['patches']` 元素提供以下字段。数组索引为 `[行, 列]`，与 `requested_mask` 同形状。

| 字段 | 要求 |
|---|---|
| `partial_boundary_mask` | 布尔数组。标记可能被已知物理边界裁切、且属于原请求的格。 |
| `physical_boundary_edges` | 按 `pinion`、`wheel` 成员提供已知物理边界的全局 FE 节点对，例如 `{"wheel": [[24, 32], [32, 40]]}`。每个节点对须是该成员所选真实工作面的一条拓扑开边。 |
| `physical_exterior_mask` | 可选布尔数组。标记原请求之外可能属于物理外部的格。认证要求它与已接受裁切格共享边，且对应轮齿面在外格和共享边上均无实际覆盖。 |

调用方可从受控试件边界取得节点对，或用[弧齿案例的 CAD 边界预检](native_fe_case.md#复用-cad-与网格进行边界预检)自动生成。`certify_native_flank_open_edges` 核对拓扑开边、CAD 裁边端点和双向弦段距离。整段上界过宽时，程序采用分段正权样条凸包重新约束距离。实际弦差超限时，可在 CAD 裁边的对应参数中点局部加密，并复查相邻 TET4 单元和边界面的连接。

`preflight_native_boundary_grid` 在指定机械位姿按实际投影交片分类，保留原请求以及 CAD 探针和网格之间的冲突。只有具备足够边界证据的格才能按裁切面积参与计算。影响求解的未决格继续阻止生成模板，并保留为未知域。通过几何预检后，仍需完成受载相位的接触验收及网格收敛验证。

## 压力、输出与验证

令 `A_eff` 为同一压力矩形内两侧真实投影工作面的交片面积之和，单位 m²。每个压力自由度满足 `f = p × A_eff`，其中 `f` 用 N、`p` 用 Pa。平均间隙、力臂与 `W` 使用一致的 `A_piece / A_eff` 权重，确保载荷、位移迹和力矩定义一致。换算只在实际交片内进行，零覆盖域没有压力自由度。

- `system['records']` 保留 `area_plane_m2`、`nominal_area_plane_m2`、原交片和覆盖证据。部分格的可视代表点取真实交片内部，原名义矩形的四角只用于完整格。
- `result['fields']` 的额外数组 `integration_area_plane_m2` 给出每格实际积分面积。`cell_area_m2` 仍为名义矩形面积。压力、参考平面合力、接触面积与齿对分载按实际积分面积汇总。
- `save_native_operator` 与 `load_native_operator` 可保存和重载原交片、载荷算子与有效面积。`audit_native_partition_geometry` 可从实际节点和网格独立复算覆盖面积、映射、载荷与力臂。
- 完整矩形的中心 P1 压力重绘与整齿覆盖审核目前适用于完整格。裁切结果应直接读取原交片及 P0 数据。已发布的 17/47 九相位案例仍使用其原输入和结果。
