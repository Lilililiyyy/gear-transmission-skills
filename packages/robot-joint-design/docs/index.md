# Robot Joint Design 文档索引

[项目首页](../README.md) · [English documentation](index.en.md)

## 开始设计

- 整理材料、载荷、安装条件与验收判据。[实际关节设计流程](practical_workflow.md)
- 给定速比、任务和包络，筛选齿轮候选并导出入选方案。[需求驱动选型](requirements_design.md)
- 调用 Python 函数，查看输入字段、单位和输出。[API 与数据契约](api.md)

## 设计案例

- 从摆台轨迹推导载荷，复算 6∶1 关节的传动、支承和机电性能。[DFKI 摆台案例](examples.md)
- 交换双级行星齿组的次序，比较二级分载、接触压力和转子内的布置空间。[双级 NGW 设计应用](two_stage_ngw.md)

### MN8014 设计案例

1. 根据 7.2∶1 速比、18 N·m 峰值任务与安装空间筛选齿轮方案。[独立选型](requirements_design.md#mn8014-的-721-独立设计)
2. 比较 16 mm 与 20 mm 齿宽的行星架结构、失准和承载结果。[结构布局与错位回填](mn8014_structure.md)
3. 复核轴向尺寸链和温升，回填共用轴承座柔度。[装配闭合与轴承座复算](mn8014_assembly.md)
4. 按模板采集 20 mm 方案的实装尺寸，判断验收结果并回填四段工况。[尺寸验收与合成验收示例](mn8014_as_built.md)

## 计算模型与校核

- [模型与公式](model.md) · [设计准则与工程边界](design_review.md)
- [承载齿面接触](contact_patterns.md) · [行星销与行星轴承](planet_support.md) · [再生母线](dc_bus.md)
- [设计裕量与有限情景](design_envelope.md) · [图表说明](figures.md)

## 对标与台架数据

- 比较齿轮单副的几何、强度、传动误差、刚度和接触压力。[MASTA 数值对标与数据清单](validation.md)
- 复算关节总成的回差、锁止扭转与效率工况。[COMPAct 公开样机对标](compact_sspg.md)
- 处理双向扭矩–角度数据，校正夹具柔度，按加载和卸载分支留验。[静态扭转标定](torsion_calibration.md) · [整试次复核](torsion_trials.md)
- 查看五个工程案例与对标的模块覆盖、数据来源和适用范围。[首页应用验证总览](../README.md#工程案例应用验证)

## 仓库与维护

| 目录 | 内容 |
| --- | --- |
| [`robot_joint/`](../robot_joint/) | 关节系统建模、选型、校核与工程输出 |
| [`gear_contact/`](../gear_contact/) | 齿轮几何、强度和齿面接触内核 |
| [`examples/`](../examples/) | 可运行输入、复算脚本和案例结果 |
| [`benchmarks/`](../benchmarks/) | 数值对标与公开样机数据 |

[版本更新记录](changelog.md#版本更新记录) · [后续计划](roadmap.md#后续计划) · [AGPL-3.0-only](../LICENSE) · [第三方来源与依赖](../THIRD_PARTY_NOTICES.md)
