"""新写机器人关节 Skill 适配：调用原字节保留的 robot_joint 内核、导出双语图表并支持独立复算。"""
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
from importlib import metadata
import json
import math
from pathlib import Path
import platform

import numpy as np

from .plotting import validate_language
from .workflow import _compare_arrays, identity as ltca_identity


def read_json(path):
    """读取 UTF-8 JSON 并拒绝非标准 NaN／Infinity。"""
    def invalid(value):
        raise ValueError('JSON不接受非有限数：' + value)
    return json.loads(Path(path).read_text(encoding='utf-8-sig'), parse_constant=invalid)


def write_json(path, value):
    from gear_contact.io import json_value
    Path(path).write_text(json.dumps(json_value(value), ensure_ascii=False, indent=2, allow_nan=False) + '\n',
                          encoding='utf-8')


def digest(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def identity():
    """逐文件核对 robot_joint 快照及共用 gear_contact 快照，防止来源漂移。"""
    import robot_joint
    manifest = read_json(Path(__file__).with_name('robot_joint_snapshot.json'))
    package = Path(robot_joint.__file__).resolve().parent
    for relative, expected in manifest['files'].items():
        if relative.startswith('robot_joint/'):
            path = package / relative.removeprefix('robot_joint/')
            if not path.is_file() or digest(path) != expected:
                raise ValueError('机器人关节内核与已登记快照不同：' + relative)
    versions = {'python': platform.python_version(), 'kernel': robot_joint.__version__}
    for name in ('gear-transmission-skills', 'numpy', 'scipy', 'matplotlib'):
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = None
    contact_id = ltca_identity()
    return {
        'source_commit': manifest['source_commit'],
        'versions': versions,
        'snapshot_sha256': digest(Path(__file__).with_name('robot_joint_snapshot.json')),
        'adapter_sha256': digest(__file__),
        'shared_contact_snapshot_sha256': contact_id['snapshot_sha256'],
        'shared_contact_version': contact_id['versions']['kernel'],
    }


def detect_mode(payload, mode='auto'):
    """按原生输入字段区分单级分析、需求选型和双级串联初算。"""
    if mode not in ('auto', 'analyze', 'design', 'two-stage'):
        raise ValueError('mode 只支持 auto、analyze、design 或 two-stage')
    if not isinstance(payload, dict):
        raise ValueError('机器人关节输入必须为 JSON 对象')
    if mode != 'auto':
        return mode
    if {'design_id', 'search', 'package', 'analysis'} <= payload.keys():
        return 'design'
    if {'stage', 'duty_segments'} <= payload.keys():
        return 'analyze'
    if {'first', 'second', 'motor_torque_n_m'} <= payload.keys() or {'stages_A', 'motor_torque_n_m'} <= payload.keys():
        return 'two-stage'
    raise ValueError('无法识别输入模式：请提供单级关节配置、需求选型配置或双级 NGW 配置，或显式指定 --mode')


def _build_two_stage_args(payload):
    from robot_joint.planetary import PlanetaryStage
    if {'first', 'second'} <= payload.keys():
        first_raw = dict(payload['first'])
        second_raw = dict(payload['second'])
    elif 'stages_A' in payload and isinstance(payload['stages_A'], list) and len(payload['stages_A']) == 2:
        assumptions = payload.get('assumptions', {})
        angle = assumptions.get('pressure_angle_rad', math.radians(20.0))
        width = assumptions.get('comparison_face_width_m', 0.008)
        first_raw = {'face_width_m': width, 'pressure_angle_rad': angle, **payload['stages_A'][0]}
        second_raw = {'face_width_m': width, 'pressure_angle_rad': angle, **payload['stages_A'][1]}
    else:
        raise ValueError('双级模式需要 first/second 或包含两级的 stages_A')
    first = PlanetaryStage(**first_raw)
    second = PlanetaryStage(**second_raw)
    return {
        'first': first,
        'second': second,
        'motor_torque_n_m': payload['motor_torque_n_m'],
        'motor_speed_rad_s': payload.get('motor_speed_rad_s'),
        'first_efficiency': payload.get('first_efficiency', 1.0),
        'second_efficiency': payload.get('second_efficiency', 1.0),
    }


def prepare_request(payload, mode='auto'):
    """校验输入结构与基本几何，不执行齿面接触迭代或候选枚举。"""
    resolved = detect_mode(payload, mode)
    data = deepcopy(payload)
    if resolved == 'analyze':
        from robot_joint.planetary import PlanetaryStage, stage_geometry
        for key in ('case_id', 'stage', 'duty_segments', 'load_sharing', 'mesh', 'support', 'bearings', 'motor', 'drive', 'thermal', 'precision'):
            if key not in data:
                raise ValueError('单级关节输入缺少必需字段：' + key)
        if not isinstance(data['duty_segments'], list) or not data['duty_segments']:
            raise ValueError('duty_segments 须为非空工况数组')
        stage_geometry(PlanetaryStage(**data['stage']))
        summary = {'mode': 'analyze', 'case_id': data['case_id'], 'duty_segment_count': len(data['duty_segments'])}
    elif resolved == 'design':
        from robot_joint.requirements_design import _inputs
        _inputs(data)
        summary = {'mode': 'design', 'design_id': data['design_id'], 'maximum_evaluations': data['maximum_evaluations']}
    else:
        from robot_joint.two_stage import two_stage_geometry
        args = _build_two_stage_args(data)
        geom = two_stage_geometry(args['first'], args['second'])
        summary = {'mode': 'two-stage', 'ratio': geom['ratio'],
                   'continuous_ring_nominal_match': geom['continuous_ring_nominal_match']}
    return resolved, data, summary


def _files(directory):
    files = {}
    for path in sorted(directory.rglob('*')):
        if path == directory / 'run.json' or not path.is_file():
            continue
        if not path.resolve().is_relative_to(directory):
            raise ValueError('结果文件越界：' + str(path))
        files[path.relative_to(directory).as_posix()] = digest(path)
    return files


def _new_directory(path):
    path = Path(path).resolve()
    path.mkdir(parents=True, exist_ok=False)
    return path


def _plot_overview(result, output_dir, *, lang='zh'):
    """生成 2×2 关节工程总览图（载荷分配、周期温升、机电包络、静态角度包络）。"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from robot_joint.figure_style import COLORS, publication_settings, save_publication_figure
    from robot_joint.precision import reversal_curve

    en = lang == 'en'
    with plt.rc_context(publication_settings(lang)):
        fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
        ax = axes[0, 0]
        n = len(result.cases)
        forces = np.array([case['sharing']['tangential_forces_n'] for case in result.cases])
        for j in range(result.inputs['stage']['planet_count']):
            ax.plot(np.arange(1, n + 1), forces[:, j], ['o-', 's--', '^-.'][j % 3],
                    label=(f'Planet {j + 1}' if en else f'行星{j + 1}'), color=COLORS[j % len(COLORS)], markersize=3)
        ax.set(xlabel='Duty segment index' if en else '工况序号',
               ylabel='Tangential force per mesh / N' if en else '每副切向力 / N',
               title='Planet load sharing' if en else '行星载荷分配')
        ax.legend(fontsize=8)

        ax = axes[0, 1]
        time = np.asarray(result.thermal['time_s'])
        temperature = np.asarray(result.thermal['temperature_k']) - 273.15
        labels = ('Motor', 'Gearbox') if en else ('电机', '减速器')
        for j, label in enumerate(labels):
            ax.plot(time, temperature[:, j], color=COLORS[j], label=label, linewidth=2)
        is_periodic = result.summary['thermal_mode'] == 'periodic_steady'
        ax.set(xlabel='Single cycle time / s' if en else '单个任务周期时间 / s',
               ylabel='Temperature / °C' if en else '温度 / °C',
               title=('Periodic steady-state thermal' if is_periodic else 'Single-cycle thermal rise') if en
               else ('周期热稳态' if is_periodic else '单次历程温升'))
        ax.legend()

        ax = axes[1, 0]
        motor = result.inputs['motor']
        w = np.linspace(0, motor['maximum_speed_rad_s'], 200)
        envelopes = (('continuous_torque_n_m', '-', 'Continuous envelope' if en else '连续包络'),
                     ('peak_torque_n_m', '--', 'Peak envelope' if en else '峰值包络'))
        for name, style, label in envelopes:
            cap = motor[name] * np.minimum(1, motor['base_speed_rad_s'] / np.maximum(w, 1e-20))
            ax.plot(w, cap, style, label=label, color='#727982' if style == '--' else COLORS[0])
        for i, case in enumerate(result.motor['segments']):
            ax.scatter(abs(case['motor_speed_rad_s']), abs(case['motor_torque_n_m']), s=55,
                       color=COLORS[i % len(COLORS)], zorder=3)
        ax.set(xlabel='Motor speed magnitude / (rad/s)' if en else '电机转速幅值 / rad/s',
               ylabel='Motor torque magnitude / (N·m)' if en else '电机转矩幅值 / N·m',
               title='Motor torque-speed operating points' if en else '机电匹配')
        ax.legend(fontsize=8)

        ax = axes[1, 1]
        max_t = max(abs(s['output_torque_n_m']) for s in result.inputs['duty_segments'])
        curve = reversal_curve(np.linspace(-max_t, max_t, 101),
                               output_backlash_rad=result.inputs['precision']['output_backlash_rad'],
                               torsional_stiffness_n_m_per_rad=result.summary['minimum_output_torsional_stiffness_n_m_per_rad'])
        factor = 180 / math.pi * 60
        flank_labels = (('positive_envelope_rad', 'Positive-flank envelope' if en else '正工作面包络', '-'),
                        ('negative_envelope_rad', 'Negative-flank envelope' if en else '负工作面包络', '--'))
        for key, label, style in flank_labels:
            ax.plot(curve['torques_n_m'], np.array(curve[key]) * factor, style, color=COLORS[0], label=label)
        ax.set(xlabel='Output torque / (N·m)' if en else '输出扭矩 / N·m',
               ylabel='Output deflection / arcmin' if en else '输出转角 / arcmin',
               title='Dual-flank static envelope (not hysteresis)' if en else '双工作面静态包络（非真实迟滞轨迹）')
        ax.legend(fontsize=8)
        for axis in axes.flat:
            axis.grid(alpha=.15)
        path = Path(output_dir) / '01_joint_overview'
        title = (f"NGW Robot Joint Analysis · {result.inputs['case_id']} (i = {result.geometry['ratio']:.3g}:1)"
                 if en else f"NGW 关节设计计算 · {result.inputs['case_id']}（速比 {result.geometry['ratio']:.3g}:1）")
        footnote = ('Quasi-static design results under supplied parameters; not a prototype test.'
                    if en else '给定参数下的准静态设计结果；不代表样机实测。')
        save_publication_figure(fig, path, title=title, footnote=footnote, language=lang)
        plt.close(fig)
    return '01_joint_overview.png'


def _plot_contact_maps(result, output_dir, *, lang='zh'):
    """绘制峰值扭矩工况下最重载行星的太阳轮-行星轮与行星轮-内齿圈齿面通过程压力图。"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from robot_joint.contact_display import draw_contact_pass, member_contact_pass_data
    from robot_joint.figure_style import publication_settings, save_publication_figure

    en = lang == 'en'
    peak_case = max(result.cases, key=lambda c: max(
        max(m.summary['max_pressure_pa'] for m in c['contacts']['sun_planet']),
        max(m.summary['max_pressure_pa'] for m in c['contacts']['planet_ring']),
    ))
    best_planet = max(range(result.inputs['stage']['planet_count']),
                      key=lambda i: max(peak_case['contacts']['sun_planet'][i].summary['max_pressure_pa'],
                                        peak_case['contacts']['planet_ring'][i].summary['max_pressure_pa']))
    sp = peak_case['contacts']['sun_planet'][best_planet]
    pr = peak_case['contacts']['planet_ring'][best_planet]
    panels = (
        ('Sun flank (sun–planet)' if en else '太阳轮齿面（外啮合）', member_contact_pass_data(sp, member='pinion'), 'pinion'),
        ('Planet flank (sun–planet)' if en else '行星轮齿面（外啮合）', member_contact_pass_data(sp, member='wheel'), 'wheel'),
        ('Planet flank (planet–ring)' if en else '行星轮齿面（内啮合）', member_contact_pass_data(pr, member='pinion'), 'pinion'),
        ('Ring flank (planet–ring)' if en else '内齿圈齿面（内啮合）', member_contact_pass_data(pr, member='wheel'), 'wheel'),
    )
    maximum_pa = max(float(d['samples'][:, 2].max()) for _, d, _ in panels)
    with plt.rc_context(publication_settings(lang)):
        fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.2), constrained_layout=True)
        for ax, (title, data, member) in zip(axes.flat, panels):
            peak_mpa = float(data['samples'][:, 2].max()) * 1e-6
            image = draw_contact_pass(ax, data, maximum_pa=maximum_pa,
                                      title=f'{title} · peak {peak_mpa:.1f} MPa' if en else f'{title} · 峰压 {peak_mpa:.1f} MPa',
                                      language=lang, member=member)
        fig.colorbar(image, ax=list(axes.flat), label='Contact pressure / MPa' if en else '接触压力 / MPa',
                     fraction=.025, pad=.02)
        torque = result.inputs['duty_segments'][peak_case['index']]['output_torque_n_m']
        title = (f"Tooth-Pass Contact Pressure Maps · {peak_case['label']} (T_out = {torque:.2f} N·m, Planet {best_planet + 1})"
                 if en else f"峰值工况齿面通过程接触压力 · {peak_case['label']}（输出扭矩 {torque:.2f} N·m，行星 {best_planet + 1}）")
        footnote = ('Strip-centre peak pressures over active meshing bounds; common colour scale across all four flanks. Not an instantaneous area.'
                    if en else '两副啮合四齿面采用统一色标；显示域为实际啮合区，条带中心峰值包络不等同瞬时承载面积。')
        save_publication_figure(fig, Path(output_dir) / '02_contact_pressure_maps',
                                title=title, footnote=footnote, language=lang)
        plt.close(fig)
    return '02_contact_pressure_maps.png'


def _plot_design_candidates(outcome, output_dir, *, lang='zh'):
    """绘制需求选型已完整校核候选的接触压力与齿轮毛坯质量权衡图。"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from robot_joint.figure_style import COLORS, publication_settings, save_publication_figure

    en = lang == 'en'
    evaluated = [c for c in outcome['candidates'] if c.get('calculation')]
    if not evaluated:
        return None
    selected_id = outcome['selected']['candidate_id'] if outcome.get('selected') else None
    with plt.rc_context(publication_settings(lang)):
        fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.6), constrained_layout=True)
        for row in evaluated:
            cid = row['candidate_id']
            is_sel = cid == selected_id
            passed = row['status'] == 'selected' or row['status'] == 'feasible'
            color = COLORS[0] if is_sel else (COLORS[2] if passed else COLORS[1])
            marker = 'D' if is_sel else ('o' if passed else 'x')
            mass_g = row['package']['gear_blank_mass_kg'] * 1e3
            p_mpa = row['calculation']['maximum_contact_pressure_pa'] * 1e-6
            stiff = row['calculation']['minimum_output_torsional_stiffness_n_m_per_rad']
            axes[0].scatter(mass_g, p_mpa, color=color, marker=marker, s=75 if is_sel else 45, zorder=4 if is_sel else 3)
            axes[1].scatter(row['package']['axial_stack_m'] * 1e3, stiff, color=color, marker=marker,
                            s=75 if is_sel else 45, zorder=4 if is_sel else 3)
            tag = (f'{cid} (selected)' if en else f'{cid}（入选）') if is_sel else cid
            axes[0].annotate(tag, (mass_g, p_mpa), xytext=(5, 4), textcoords='offset points', fontsize=7.5)
            axes[1].annotate(tag, (row['package']['axial_stack_m'] * 1e3, stiff), xytext=(5, 4),
                             textcoords='offset points', fontsize=7.5)
        axes[0].set(xlabel='Gear blank mass / g' if en else '齿轮毛坯质量 / g',
                    ylabel='Peak contact pressure / MPa' if en else '峰值接触压力 / MPa',
                    title='Evaluated candidates: pressure vs mass' if en else '完整校核候选：峰压与质量')
        axes[1].set(xlabel='Axial stack length / mm' if en else '轴向总长 / mm',
                    ylabel='Min. output stiffness / (N·m/rad)' if en else '最小输出扭转刚度 / (N·m/rad)',
                    title='Evaluated candidates: stiffness vs stack' if en else '完整校核候选：刚度与轴向尺寸')
        for ax in axes:
            ax.grid(alpha=.2)
        title = (f"Requirements-Driven NGW Selection · {outcome['candidate_count']} enumerated, {outcome['evaluated_count']} fully evaluated"
                 if en else f"NGW 需求选型 · 枚举 {outcome['candidate_count']} 个候选，完整校核 {outcome['evaluated_count']} 个")
        footnote = ('Diamond marks the selected candidate under the configured ranking and constraints.'
                    if en else '菱形标记满足约束并按配置顺序入选的方案；其余点为已完整校核候选。')
        save_publication_figure(fig, Path(output_dir) / '03_candidates_tradeoff',
                                title=title, footnote=footnote, language=lang)
        plt.close(fig)
    return '03_candidates_tradeoff.png'


def _write_report(output, mode, data, summary):
    lines = ['# 机器人关节（NGW）设计与校核报告', '',
             '实现性质：新写 Skill 适配，调用原字节保留的公开 `robot_joint` 计算内核与共用 `gear_contact` 快照。', '',
             f"任务模式：`{mode}`。", '']
    if mode == 'analyze':
        lines += [
            f"方案：`{summary['case_id']}`，速比：{summary['ratio']:.6g}:1，工况数：{summary['duty_segment_count']}。",
            f"已配置判据汇总：`configured_checks_pass={summary['configured_checks_pass']}`。", '',
            '| 关键指标 | 数值 |', '| --- | ---: |',
            f"| 最大行星均载系数 | {summary['maximum_load_share_factor']:.6g} |",
            f"| 最大局部接触压力 / MPa | {summary['maximum_contact_pressure_pa'] * 1e-6:.6g} |",
            f"| 最小输出扭转刚度 / (N·m/rad) | {summary['minimum_output_torsional_stiffness_n_m_per_rad']:.6g} |",
            f"| 最大确定性角度预算 / arcmin | {summary['maximum_angle_budget_rad'] * 180 / math.pi * 60:.6g} |",
            f"| 电机最高温度 / °C | {summary['maximum_motor_temperature_k'] - 273.15:.4f} |",
            f"| 减速器最高温度 / °C | {summary['maximum_gear_temperature_k'] - 273.15:.4f} |", '',
            '完整明细见 `calculation/report.md`、`calculation/summary.json`、`calculation/constraint_margins.json` 及各工况原数组。',
        ]
    elif mode == 'design':
        selected = summary.get('selected')
        lines += [
            f"需求标识：`{summary['design_id']}`，状态：`{summary['status']}`。",
            f"枚举候选数：{summary['candidate_count']}，完整校核数：{summary['evaluated_count']}。",
        ]
        if selected:
            stage = selected['stage']
            calc = selected['calculation']
            pkg = selected['package']
            lines += [
                f"入选方案：`{selected['candidate_id']}`（齿数 {stage['sun_teeth']}/{stage['planet_teeth']}/{stage['ring_teeth']}，"
                f"{stage['planet_count']} 行星，模数 {stage['module_m'] * 1e3:.3g} mm，齿宽 {stage['face_width_m'] * 1e3:.3g} mm，速比 {selected['ratio']:.4g}:1）。", '',
                '| 指标 | 数值 |', '| --- | ---: |',
                f"| 外径 / mm | {pkg['outer_diameter_m'] * 1e3:.4g} |",
                f"| 轴向总长 / mm | {pkg['axial_stack_m'] * 1e3:.4g} |",
                f"| 齿轮毛坯质量 / g | {pkg['gear_blank_mass_kg'] * 1e3:.4g} |",
                f"| 最大局部接触压力 / MPa | {calc['maximum_contact_pressure_pa'] * 1e-6:.6g} |",
                f"| 最大行星均载系数 | {calc['maximum_load_share_factor']:.6g} |",
                f"| 最小输出扭转刚度 / (N·m/rad) | {calc['minimum_output_torsional_stiffness_n_m_per_rad']:.6g} |", '',
                '完整候选表见 `design/candidates.csv`，入选方案可复算输入见 `design/selected_input.json`。',
            ]
        else:
            lines += ['未在给定搜索空间和约束下找到可行候选；原因详见 `design/candidates.csv` 与 `design/selection.json`。']
    else:
        lines += [
            f"双级总速比：{summary['ratio']:.6g}:1，总正向效率：{summary['total_efficiency']:.6g}。",
            f"电机输入扭矩：{summary['motor_torque_n_m']:.6g} N·m，输出扭矩：{summary['output_torque_n_m']:.6g} N·m。",
            f"共用连续内齿圈名义匹配：{summary['continuous_ring_nominal_match']}。", '',
            '逐级尺寸、切向力与转速详见 `calculation/two_stage.json`。',
        ]
    lines += [
        '', '## 适用边界与复算', '',
        '- 模型采用零变位直齿、小变形、线弹性与准静态协调假设；不替代样机试验与完整疲劳认证。',
        '- 运行 `gear-robot-joint replay 本结果目录 --output 新目录` 验证文件哈希、源码身份并独立重算全部数据。', '',
    ]
    (output / 'report.md').write_text('\n'.join(lines), encoding='utf-8')


def run_case(payload, output, *, mode='auto', plots=False, lang='zh'):
    """执行单级分析、需求选型或双级串联初算，并保存完整 SHA-256 清单。"""
    validate_language(lang)
    resolved, data, _ = prepare_request(payload, mode=mode)
    before = identity()
    output = _new_directory(output)
    run = {
        'schema': 1,
        'workflow': 'robot-joint-design',
        'mode': resolved,
        'status': 'running',
        'analysis_completed': False,
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'identity': before,
        'plots': plots,
        'plot_language': lang,
        'validation': {'numerical_replay': '尚未复算', 'physical_validation': False},
    }
    write_json(output / 'inputs.json', data)
    write_json(output / 'run.json', run)
    try:
        figure_files = []
        if resolved == 'analyze':
            from robot_joint.analysis import analyze_joint
            from robot_joint.io import export_joint
            result = analyze_joint(data)
            export_joint(result, output / 'calculation', plots=False)
            summary = {
                'case_id': result.inputs['case_id'],
                'ratio': result.geometry['ratio'],
                'duty_segment_count': len(result.cases),
                'configured_checks_pass': result.summary['configured_checks_pass'],
                'maximum_load_share_factor': result.summary['maximum_load_share_factor'],
                'maximum_contact_pressure_pa': result.summary['maximum_contact_pressure_pa'],
                'minimum_output_torsional_stiffness_n_m_per_rad': result.summary['minimum_output_torsional_stiffness_n_m_per_rad'],
                'maximum_angle_budget_rad': result.summary['maximum_angle_budget_rad'],
                'maximum_motor_temperature_k': result.summary['maximum_motor_temperature_k'],
                'maximum_gear_temperature_k': result.summary['maximum_gear_temperature_k'],
            }
            if plots:
                fig_dir = output / 'figures'
                figure_files.append(_plot_overview(result, fig_dir, lang=lang))
                figure_files.append(_plot_contact_maps(result, fig_dir, lang=lang))
        elif resolved == 'design':
            from robot_joint.requirements_design import design_joint_from_requirements
            from robot_joint.requirements_design_cli import export_requirement_design
            outcome = design_joint_from_requirements(data)
            export_requirement_design(data, outcome, output / 'design', full_selected=True)
            summary = {
                'design_id': data['design_id'],
                'status': outcome['status'],
                'candidate_count': outcome['candidate_count'],
                'evaluated_count': outcome['evaluated_count'],
                'selected': outcome['selected'],
            }
            if plots:
                fig_dir = output / 'figures'
                cand_fig = _plot_design_candidates(outcome, fig_dir, lang=lang)
                if cand_fig:
                    figure_files.append(cand_fig)
                if outcome['selected_result'] is not None:
                    figure_files.append(_plot_overview(outcome['selected_result'], fig_dir, lang=lang))
                    figure_files.append(_plot_contact_maps(outcome['selected_result'], fig_dir, lang=lang))
        else:
            from robot_joint.two_stage import analyze_two_stage
            args = _build_two_stage_args(data)
            result = analyze_two_stage(**args)
            calc_dir = output / 'calculation'
            calc_dir.mkdir(parents=True, exist_ok=True)
            write_json(calc_dir / 'two_stage.json', result)
            summary = {
                'ratio': result['ratio'],
                'motor_torque_n_m': args['motor_torque_n_m'],
                'output_torque_n_m': result['output_torque_n_m'],
                'total_efficiency': result['total_efficiency'],
                'continuous_ring_nominal_match': result['continuous_ring_nominal_match'],
            }
        if identity() != before:
            raise ValueError('运行期间源码或数值环境发生变化')
        _write_report(output, resolved, data, summary)
        run.update(status='completed', analysis_completed=True, summary=summary, figures=figure_files)
    except Exception as error:
        run.update(status='failed', analysis_completed=False, error_type=type(error).__name__, message=str(error))
        raise
    finally:
        run['files'] = _files(output)
        write_json(output / 'run.json', run)
    return run


def _compare_values(old, new, *, rtol=1e-9, atol=1e-12, path='', differences=None):
    if differences is None:
        differences = []
    if isinstance(old, bool) or isinstance(new, bool):
        same = type(old) is type(new) and old == new
    elif isinstance(old, (int, float)) and isinstance(new, (int, float)):
        same = (old == new) or (math.isfinite(old) and math.isfinite(new)
                                and math.isclose(old, new, rel_tol=rtol, abs_tol=atol))
    elif isinstance(old, dict) and isinstance(new, dict):
        same = old.keys() == new.keys()
        if same:
            for key in old:
                _compare_values(old[key], new[key], rtol=rtol, atol=atol, path=f'{path}.{key}', differences=differences)
            return differences
    elif isinstance(old, list) and isinstance(new, list):
        same = len(old) == len(new)
        if same:
            for index, (a, b) in enumerate(zip(old, new)):
                _compare_values(a, b, rtol=rtol, atol=atol, path=f'{path}[{index}]', differences=differences)
            return differences
    else:
        same = type(old) is type(new) and old == new
    if not same:
        differences.append(path or '$')
    return differences


def _compare_contact_tree(old_root, new_root):
    old_arrays = sorted(p.relative_to(old_root).as_posix() for p in old_root.rglob('arrays.npz'))
    new_arrays = sorted(p.relative_to(new_root).as_posix() for p in new_root.rglob('arrays.npz'))
    if old_arrays != new_arrays:
        return False, [{'error': '接触数组文件集合不一致', 'old_count': len(old_arrays), 'new_count': len(new_arrays)}]
    records = []
    for relative in old_arrays:
        rows = _compare_arrays(old_root / relative, new_root / relative)
        records.append({'file': relative, 'passed': all(r['passed'] for r in rows), 'array_count': len(rows)})
    return all(r['passed'] for r in records), records


def replay_run(original, output, *, plots=False, lang=None):
    """验证原结果文件哈希与内核身份后，从 inputs.json 独立重算并比较全部数值与接触数组。"""
    original = Path(original).resolve()
    output = Path(output).resolve()
    if output.is_relative_to(original) or original.is_relative_to(output):
        raise ValueError('复算目录与原结果目录不能互相包含')
    saved = read_json(original / 'run.json')
    if saved.get('workflow') != 'robot-joint-design' or saved.get('status') != 'completed':
        raise ValueError('仅可复算已完成的机器人关节 Skill 结果')
    plot_lang = validate_language(saved.get('plot_language', 'zh') if lang is None else lang)
    files = _files(original)
    if 'inputs.json' not in files or files != saved.get('files'):
        raise ValueError('原结果文件缺失、含未登记文件或 SHA256 不符')
    if identity() != saved['identity']:
        raise ValueError('当前源码或数值环境与原结果不同，不能登记为同环境复算')
    mode = saved['mode']
    run_case(read_json(original / 'inputs.json'), output, mode=mode, plots=plots, lang=plot_lang)

    differences = []
    array_records = []
    arrays_passed = True
    if mode == 'analyze':
        for rel in ('calculation/summary.json', 'calculation/constraint_margins.json',
                    'calculation/motor.json', 'calculation/thermal.json', 'calculation/bearings.json'):
            differences.extend(_compare_values(read_json(original / rel), read_json(output / rel), path=rel))
        arrays_passed, array_records = _compare_contact_tree(original / 'calculation', output / 'calculation')
    elif mode == 'design':
        for rel in ('design/selection.json', 'design/selected_margins.json'):
            differences.extend(_compare_values(read_json(original / rel), read_json(output / rel), path=rel))
        if (original / 'design/candidates.csv').read_text(encoding='utf-8-sig') != (output / 'design/candidates.csv').read_text(encoding='utf-8-sig'):
            differences.append('design/candidates.csv')
        if (original / 'design/selected_full').is_dir():
            arrays_passed, array_records = _compare_contact_tree(original / 'design/selected_full',
                                                                 output / 'design/selected_full')
    else:
        differences.extend(_compare_values(read_json(original / 'calculation/two_stage.json'),
                                           read_json(output / 'calculation/two_stage.json'),
                                           path='calculation/two_stage.json'))

    result = {
        'schema': 'robot_joint_replay_v1',
        'mode': mode,
        'reference_run_sha256': digest(original / 'run.json'),
        'passed': (not differences) and arrays_passed,
        'differences': differences,
        'contact_arrays_checked': len(array_records),
        'contact_arrays_passed': arrays_passed,
        'scope': '同源码与数值环境的独立重新求解与全数组复现；不构成样机试验验证',
    }
    write_json(output / 'replay.json', result)
    run = read_json(output / 'run.json')
    run['validation']['numerical_replay'] = '通过' if result['passed'] else '失败'
    run['files'] = _files(output)
    write_json(output / 'run.json', run)
    return result
