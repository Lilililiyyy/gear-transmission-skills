# 双向扭转试次归档与复核

[中文](torsion_trials.md) · [English](torsion_trials.en.md)

用整次试验的时序将正向加载、正向卸载、反向加载和反向卸载分别处理。每条输出保存源数据行号和阶段。既有[静态窗口标定](torsion_calibration.md)适合已整理的承载点，新入口适合直接接收试次时序并记录台架边界。

## 试次输入

每条试次包含独立的 CSV 和元数据。可以映射原表头并保存原文件，不必重命名或改写测量数据。复制[双试次模板](../examples/torsion_trial_template/study.json)以及同目录的两份 CSV，可直接用自己的测量文件替换。

|字段|约定|
|---|---|
|`time_s`|时间 s，全试次严格递增|
|`torque_n_m`|已经折算到输出侧的有符号转矩，N·m。元数据 `torque_polarity` 显式选 +1 或 −1|
|`input_encoder_rad` / `output_encoder_rad`|输入、输出端原始有符号角度，rad，已解绕。活动端必需，另一端可测量以记录夹具实际位移|
|`phase`|`loading`、`unloading`、`hold`、`transition`。实测转矩用控制时序或人工标签指定阶段|
|`trial_id`、`specimen_id`、`setup_id`、`angle_reference_id`|完整试次、样机、装夹和角度零点标识|
|`locked_port`、`gear_ratio`、`encoder_polarity`|锁止端 `input` 或 `output`、正速比、已提供编码器各自的极性|
|`torque_source`、`data_kind`、`source_ref`|分别记录实测反力 `measured_reaction` 或指令 `command`、实物 `bench` 或合成 `synthetic`、原始试次来源|
|`fixture_compliance_rad_per_n_m`、`fixture_calibration_ref`|输出侧串联夹具柔度及其独立来源。未知时两项均为 null。已经修正的角度可填 0 并注明修正依据|

统一角度为 `θ相对 = θ输入/i − θ输出`，各编码器先乘其声明极性。只提供活动端时，锁止端角位移计为零。已知夹具柔度时，`θ修正 = θ相对 − C夹具·T`。预处理中应使用共同角度参考。双编码器直接记录的锁止端位移与额外夹具修正应核对边界，避免重复扣除。等效扭矩来自输入侧测量时，折算规则与传感器口径应写入 `source_ref`。

窗内拟合采用 `loading` 和 `unloading`。阶梯加载时可按平台的到达方向标注已稳定的采样，其他保持点标为 `hold`。过零和换向过程标为 `transition`，指定零扭矩带内的点统一归为 `transition`。只有指令扭矩试次允许从扭矩幅值增减推断阶段。单次报告按同一工作面、相同扭矩值统计卸载与加载的平均角差。

## 整试次留验

- `audit` 对单次记录分支描述，允许指令扭矩或未知夹具柔度。报告适用级别为 `one_trial_description`。
- `fit` 和 `verification` 分别用于拟合与留验。两组需要同一台样机、同一测量口径和已知夹具柔度。试次 ID 和原始扭矩、编码器信号均须独立，重复信号即使改名或整体平移时间也会被拒绝。试次独立性最终来自采集计划和原始记录。
- 对加载、卸载各调用既有窗口拟合，以工作面区分正反向。各拟合分支至少三个不同扭矩点，各留验分支至少两个落在该分支拟合范围内的扭矩点。所有分支的留验角度误差均应满足用户设定的限值。

返回的留验性质为同装夹情况下的重复试次预测，`data_kind=synthetic` 时仅为合成验收。标定支承参数仍需独立的柔度量或实际反力曲线。分支角差和截距间隔应与单独测得的空载回差分别报告。

```bash
python -m robot_joint.torsion_trial_cli --study examples/torsion_trial_template/study.json --output output/torsion_trials
```

输出 `summary.json`、`normalized.csv`、可选 `fit_and_verification.csv` 与输入输出哈希清单。可追加 `--plots zh`、`en` 或 `both`。留验超限仍保存报告并返回退出码 1。输入和计算失败返回 2。

## 公开样机的结论

用固定来源的 COMPAct 7.2∶1 原始扫描执行单次描述。2–18 N·m 幅值窗口内结果如下。每分支有 641 点。

|分支|加载刚度 (N·m/rad)|卸载刚度 (N·m/rad)|
|---|---:|---:|
|正向|166.2|489.5|
|反向|187.4|460.8|

正向在 2.075 N·m 时，加载与卸载角差约 **4.54°**。这个带载角差与独立空载试验的 **0.5906°** 属于不同试验量。单次扫描已显示持续的加载历史影响。现阶段宜先获取同装夹的重复试次、同步反力扭矩及夹具标定，再对照含结构柔度和加载历史的模型。

![公开扭转扫描和四条承载分支的拟合刚度](../benchmarks/results/compact_torsion_trial/trial_zh.png)

若已按[上一版样机对标](compact_sspg.md)下载固定源文件，可直接复算：

```bash
python -m robot_joint.torsion_trial_cli --study benchmarks/reference/compact_sspg/torsion_trial_study.json --source-dir output/compact_source --output output/compact_trial --plots both
```

[分支报告](../benchmarks/results/compact_torsion_trial/summary.json) · [原始试次配置](../benchmarks/reference/compact_sspg/torsion_trial_study.json)
