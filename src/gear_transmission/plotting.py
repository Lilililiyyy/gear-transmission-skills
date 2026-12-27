"""新写通用绘图适配：复用新版案例后处理，支持中英双语标签及自适应收敛图。"""
from contextlib import contextmanager
from functools import partial
from pathlib import Path
import re
import textwrap

import numpy as np
from gear_contact.io import write_json
from gear_contact.plotting import _pyplot, _save, _csv
from gear_contact.contact_display import (contact_pass_data, contact_pressure_colormap,
    draw_contact_pass, plot_contact_pass_comparison)
from gear_ltca_snapshot.examples.case_contact_plotting import (
    repeat_cycle_for_display, _project_line_samples, _endpoint_display, _band_values, _draw_band)
from gear_ltca_snapshot.examples.case_geometry_plotting import plot_case_geometry


# 复用源工程绘图函数时的英文标签映射；只改显示文字，不改变任何求解数组或指标。
_EN_TRANSLATIONS = {
    '圆柱齿轮单案例输入几何：': 'Cylindrical gear input geometry: ',
    '法向模数=': 'normal module=',
    ' 齿，': ' teeth, ',
    '端面为理想渐开线；基圆以下径向延拓、根圆弧连接，不表示刀具过渡或干涉判定。':
        'Transverse profiles are ideal involutes with radial extension below the base circle and circular root arcs (not cutter fillets or interference checks).',
    '虚线为参考圆、点线为基圆；展示相位不等于LTCA相位。曲面若含等效边界间隙，也按输入原值保留。':
        'Dashed: reference circle; dotted: base circle. Display phase is not an LTCA phase; equivalent boundary gaps in the input surface are preserved as given.',
    'a  输入几何的端面齿形与参考圆／基圆': 'a  Transverse profiles with reference and base circles',
    'b  工作节圆点附近的理论齿廓（同尺度）': 'b  Theoretical profiles near the operating pitch point (equal scale)',
    'c  实际齿宽与轴偏；竖向只区分两轮': 'c  Face widths and axial offset (vertical axis separates gears only)',
    'd  输入曲面的两条中线（含原零基准）': 'd  Mid-lines of the input modification surface (with zero datum)',
    '对应完整齿廓／齿宽的归一化因子': 'Normalised profile / lead coordinate',
    '法向去除／间隙 / μm': 'Normal removal / gap / μm',
    '未传入修形对象；不推断为无修形': 'Modification object not supplied (not assumed zero)',
    '端面 x / mm': 'Transverse x / mm',
    '端面 y / mm': 'Transverse y / mm',
    '轴向位置 / mm': 'Axial position / mm',
    '小轮齿廓中线': 'Pinion profile mid-line',
    '小轮齿向中线': 'Pinion lead mid-line',
    '大轮齿廓中线': 'Wheel profile mid-line',
    '大轮齿向中线': 'Wheel lead mid-line',
    '小轮整齿通过程接触压力比较': 'Pinion Tooth-Pass Contact Pressure Comparison',
    '坐标限于两轮实际啮合区；重复材料点取周期最大值，灰色为剩余未覆盖区。':
        'Displayed over the active meshing zone of both gears; repeated material points take the cycle maximum. Grey denotes uncovered area.',
    '中心模型仅在原积分单元内提供边界显示支撑；本图不是瞬时接触面积。':
        'Strip-centre models extend display support only within end strips; this envelope is not an instantaneous contact area.',
    '多工况方案取舍：两项指标越小越好': 'Multi-load design trade-off (lower is better on both axes)',
    '工况集合中的最坏 TE 峰峰值 / μm': 'Worst peak-to-peak normal TE across loads / μm',
    '工况集合中的最高条带中心压力 / MPa': 'Worst strip-centre peak pressure across loads / MPa',
    '工况集合中的最高接触线端点压力 / MPa': 'Worst endpoint peak pressure across loads / MPa',
    '（Pareto）': ' (Pareto)',
    '齿宽坐标 / mm': 'Face-width coordinate / mm',
    '小轮展长 / mm': 'Pinion roll distance / mm',
    '接触压力 / MPa': 'Contact pressure / MPa',
    '端点峰压': 'Endpoint peak',
    '中心峰压': 'Centre peak',
    '当前方案': 'Current design',
    '无鼓形': '0 μm crown',
    '小轮': 'Pinion',
    '大轮': 'Wheel',
    'μm鼓形': ' μm crown',
    '鼓形': ' crown',
    '：': ': ',
    '；': '; ',
    '，': ', ',
}


def validate_language(lang):
    if lang not in ('zh', 'en'):
        raise ValueError('图表语言只支持 zh 或 en：' + str(lang))
    return lang


def _translate_label(value, *, strict=False):
    text = str(value)
    for source in sorted(_EN_TRANSLATIONS, key=len, reverse=True):
        text = text.replace(source, _EN_TRANSLATIONS[source])
    if strict and re.search(r'[\u3400-\u9fff]', text):
        raise ValueError('英文图表存在未翻译标签：' + value)
    return text


@contextmanager
def english_figure_labels(*, strict=False):
    """在保存图表时将上游中文标签转为英文并切换无衬线字体，不修改计算数据。"""
    from matplotlib.figure import Figure
    from matplotlib.text import Text
    from matplotlib.ticker import FixedFormatter
    original_save = Figure.savefig

    def save(figure, *args, **kwargs):
        for axes in figure.axes:
            for axis in (axes.xaxis, axes.yaxis):
                formatter = axis.get_major_formatter()
                if isinstance(formatter, FixedFormatter):
                    formatter.seq = [_translate_label(label, strict=strict) for label in formatter.seq]
                elif isinstance(getattr(formatter, 'func', None), partial):
                    for argument in formatter.func.args:
                        if isinstance(argument, dict):
                            argument.update({k: _translate_label(v, strict=strict) for k, v in argument.items()})
        for artist in figure.findobj(match=Text):
            translated = _translate_label(artist.get_text(), strict=strict)
            if artist in figure.texts and artist.get_position()[1] < .2:
                translated = '\n'.join(textwrap.fill(line, width=136) for line in translated.splitlines())
                artist.set_fontsize(min(artist.get_fontsize(), 7.8))
            artist.set_text(translated)
            artist.set_fontfamily('DejaVu Sans')
        return original_save(figure, *args, **kwargs)

    Figure.savefig = save
    try:
        yield
    finally:
        Figure.savefig = original_save


def plot_contact_pass_comparison_localized(results, output, *, lang='zh'):
    """复用源工程整齿通过程比较图；英文模式仅替换标签，原数据和指标不变。"""
    validate_language(lang)
    if lang == 'en':
        with english_figure_labels():
            return plot_contact_pass_comparison(results, output)
    return plot_contact_pass_comparison(results, output)


def plot_design_study_localized(study, output, *, lang='zh'):
    """复用源工程多工况 Pareto 权衡图，支持英文标签输出。"""
    from gear_contact.plotting import plot_design_study
    validate_language(lang)
    if lang == 'en':
        with english_figure_labels():
            return plot_design_study(study, output)
    return plot_design_study(study, output)


def plot_cycles(results, output, *, lang='zh'):
    """原样重复三个稳态周期，端点与中心峰压分别绘制，保留物理起采相位。"""
    validate_language(lang)
    en = lang == 'en'
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    plt = _pyplot()
    if en:
        plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial']
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 7.4))
    fig.subplots_adjust(left=.10, right=.97, bottom=.19, top=.87, hspace=.46, wspace=.30)
    raw, shown = [], []
    panels = (
        (axes[0, 0], 2, 1e6, 'a  Loaded normal TE' if en else 'a  承载法向 TE',
         'Normal approach / μm' if en else '接近量 / μm'),
        (axes[0, 1], 3, 1e-6, 'b  Normal mesh stiffness' if en else 'b  法向刚度',
         'Stiffness / (N/μm)' if en else '刚度 / (N/μm)'),
        (axes[1, 0], 4, 1e-6, 'c  Peak contact pressure per phase' if en else 'c  每相位峰值压力',
         'Pressure / MPa' if en else '压力 / MPa'),
        (axes[1, 1], 6, 1., 'd  Total normal load' if en else 'd  总法向载荷',
         'Normal load / N' if en else '载荷 / N'),
    )
    xlabel = 'Mesh periods from first sampled position' if en else '相对起采位置 / 基节周期'
    for label, result in results.items():
        shown_label = _translate_label(label) if en else label
        centre = np.array([np.max(r.pressure_pa, initial=0.) for r in result.rotations])
        endpoint = np.array([np.max(r.endpoint_pressure['pressure_pa'], initial=0.)
                             for r in result.rotations]) if all(r.endpoint_pressure is not None for r in result.rotations) else None
        force = np.array([r.solution.forces_n.sum() for r in result.rotations])
        cycle = np.column_stack((np.arange(len(result.phase))/len(result.phase), result.phase,
            result.normal_approach_m, result.mesh_stiffness_n_per_m, centre,
            centre if endpoint is None else endpoint, force))
        display = repeat_cycle_for_display(cycle, 3)
        raw.extend((label, *row) for row in cycle)
        shown.extend((label, *row, i % len(cycle), i == len(display)-1) for i, row in enumerate(display))
        for ax, column, scale, title, ylabel in panels:
            ax.plot(display[:, 0], display[:, column]*scale, marker='.', markersize=3, label=shown_label)
            ax.set(title=title, xlabel=xlabel, ylabel=ylabel, xlim=(0, 3), xticks=(0, 1, 2, 3))
            ax.grid(alpha=.6)
        if endpoint is not None:
            suffix = ': endpoint' if en else '：端点'
            axes[1, 0].plot(display[:, 0], display[:, 5]*1e-6, '--', label=shown_label + suffix)
    axes[0, 0].legend(loc='upper left', fontsize=8)
    axes[1, 0].legend(fontsize=8)
    footnote = ('One steady-state mesh period repeated three times with periodic closure (not a multi-cycle transient solve).\n'
                'Centre and endpoint peak pressures are kept separate; centre values are never relabelled as endpoints.'
                if en else
                '同一个稳态周期原样重复三次；末端增加起点作为闭合点，不是连续多周期时域求解。\n'
                '中心峰压与独立端点峰压分开保留，未计算端点时不将中心压力标为端点压力。')
    fig.text(.5, .045, footnote, ha='center', fontsize=8.3)
    _save(fig, output, '03_ltca_cycle')
    plt.close(fig)
    columns = ('design', 'cycle_fraction', 'physical_phase', 'normal_approach_m', 'mesh_stiffness_n_per_m',
               'centre_peak_pressure_pa', 'display_peak_pressure_pa', 'normal_force_n')
    _csv(output/'03_ltca_cycle.csv', columns, raw)
    _csv(output/'03_ltca_cycle_display.csv', (columns[0], 'display_cycle_position', *columns[2:],
         'source_sample_index', 'periodic_closure'), shown)


def plot_result(result, output, *, lang='zh'):
    """输出输入几何、三周期、瞬时压力带、材料坐标及整齿通过程图和 SI 数据。"""
    validate_language(lang)
    en = lang == 'en'
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    plt = _pyplot()
    if en:
        plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial']
        with english_figure_labels():
            plot_case_geometry(result.pair, output, modification_pinion=result.inputs['modification_pinion'],
                               modification_wheel=result.inputs['modification_wheel'])
    else:
        plot_case_geometry(result.pair, output, modification_pinion=result.inputs['modification_pinion'],
                           modification_wheel=result.inputs['modification_wheel'])
    plot_cycles({'Current design' if en else '当前方案': result}, output, lang=lang)
    phase_index = 0
    rotation = result.rotations[phase_index]
    pairs = np.unique(rotation.grid.tooth_pair_index)
    pair_index = int(max(pairs, key=lambda k: rotation.solution.forces_n[rotation.grid.tooth_pair_index == k].sum()))
    line = _project_line_samples(rotation, pair_index, np.cos(result.pair.base_helix_angle_rad))
    endpoints = line['endpoints']
    peak = line['peak_pa'] if endpoints is None else endpoints['pressure_pa']
    half_width = line['half_width_m'] if endpoints is None else endpoints['half_width_m']
    extent = max(float(np.max(half_width, initial=0.))*1.25, 1e-6)
    normal = np.linspace(-extent, extent, 122)
    intervals = line['intervals_m']
    if endpoints is not None:
        edges, peak, half_width = _endpoint_display(line['edges_m'], peak, half_width)
        intervals = np.column_stack((edges[:-1], edges[1:]))
    band = _band_values(peak, half_width, normal)
    from matplotlib.colors import Normalize
    fig, ax = plt.subplots(figsize=(10.7, 4.5))
    fig.subplots_adjust(bottom=.25, top=.85, left=.10, right=.88)
    image = _draw_band(ax, intervals, normal, band, cmap=plt.get_cmap('coolwarm'),
                       norm=Normalize(0., max(float(np.max(peak, initial=0.))*1e-6, 1.)))
    ax.set_facecolor('#E7EBEF')
    ax.set(xlim=(intervals[:, 0].min()*1e3, intervals[:, 1].max()*1e3), ylim=(-extent*1e6, extent*1e6),
           xlabel='Along contact line s / mm' if en else '沿接触线 s / mm',
           ylabel='Across contact line n / μm' if en else '垂直接触线 n / μm',
           title=(f'Instantaneous pressure (single phase & pair): phase {result.phase[phase_index]:.6g}, tooth pair {pair_index:+d}'
                  if en else f'同相位、单齿对瞬时压力：相位 {result.phase[phase_index]:.6g}，齿对 {pair_index:+d}'))
    fig.colorbar(image, ax=ax, label='Contact pressure / MPa' if en else '接触压力 / MPa')
    band_note = (('Strip-centre Hertz pressure band' if endpoints is None else 'Endpoint-interpolated Hertz pressure band')
                 + '; axes use different scales.\nDisplay post-processing does not alter raw pressure, strip loads or metrics.'
                 if en else
                 ('中心条带压力带' if endpoints is None else '独立端点压力及半宽插值的 Hertz 带')
                 + '；两轴显示比例不同。\n显示后处理不修改原压力、条带力或评价指标。')
    fig.text(.5, .055, band_note, ha='center', fontsize=8.5)
    _save(fig, output, '04_contact_pattern')
    plt.close(fig)
    data = contact_pass_data(result)
    points = data['samples']
    np.savez_compressed(output/'contact_plot_data.npz', **{k: v for k, v in data.items() if isinstance(v, np.ndarray)},
        instant_intervals_m=intervals, instant_normal_edges_m=normal, instant_band_pressure_pa=band,
        instant_raw_cell_peak_pa=line['peak_pa'], instant_raw_cell_force_n=line['force_n'],
        instant_raw_endpoint_peak_pa=np.array([]) if endpoints is None else endpoints['pressure_pa'])
    _csv(output/'07_project_contact_pass_samples.csv', ('face_coordinate_from_left_m', 'roll_pinion_m',
        'pressure_pa', 'extended_pinion', 'extended_wheel'), points)
    cmap = contact_pressure_colormap()
    fig, ax = plt.subplots(figsize=(8., 6.2))
    maximum = max(float(points[:, 2].max())*1e-6, 1.)
    image = draw_contact_pass(ax, data, maximum_pa=maximum*1e6,
                              title='Pinion tooth-pass contact pressure' if en else '小轮整齿通过程接触压力')
    if en:
        ax.set(xlabel='Face-width coordinate / mm', ylabel='Pinion roll distance / mm')
    fig.colorbar(image, ax=ax, label='Contact pressure / MPa' if en else '接触压力 / MPa', fraction=.045, pad=.03)
    fig.subplots_adjust(left=.11, right=.84, bottom=.23, top=.91)
    if en:
        def_en = ('Independent endpoint pressure' if data['definition'] == '独立端点压力'
                  else 'Strip-centre pressure (no independent endpoints in this model)')
        sup_en = ('Original independent endpoints without extra boundary display support.'
                  if data['definition'] == '独立端点压力'
                  else 'End strip centre values extended only to their own integration cell boundary (not an endpoint solve).')
        pass_note = (def_en + '; repeated material points take the cycle maximum.\n'
                     'Displayed over the active meshing zone; grey is uncovered, extended branches saved separately.\n' + sup_en)
    else:
        pass_note = (data['definition'] + '；重复材料点取周期最大值。\n'
                     '显示域为两轮实际啮合区；灰色为剩余未覆盖，延伸分支另存。\n' + data['support_definition'])
    fig.text(.5, .045, pass_note, ha='center', fontsize=8.2)
    _save(fig, output, '07_project_contact_pass')
    plt.close(fig)
    # 材料坐标图保留所有相位和延伸分支，不把通过程包络当作同时承载面积。
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.7), sharex=True, sharey=True)
    first_count = len(rotation.endpoint_pressure['pressure_pa']) if endpoints is not None else len(rotation.pressure_pa)
    coord_panels = ((axes[0], points[:first_count], 'a  First sampled phase' if en else 'a  第一采样相位'),
                    (axes[1], points, 'b  Sampled locations over one cycle' if en else 'b  一个周期的采样位置'))
    for ax, own, title in coord_panels:
        extended = np.any(own[:, 3:5].astype(bool), axis=1)
        for mask, marker in ((~extended, 'o'), (extended, '^')):
            if mask.any():
                image = ax.scatter(own[mask, 0]*1e3, own[mask, 1]*1e3, c=own[mask, 2]*1e-6,
                                   s=6, marker=marker, cmap=cmap, vmin=0., vmax=maximum)
        for bound in result.pair.pinion.involute_roll_bounds_m:
            ax.axhline(bound*1e3, ls='--', color='#667A88', lw=.65)
        ax.set(title=title,
               xlabel='Pinion face coordinate from left / mm' if en else '小轮左端起齿宽坐标 / mm',
               ylabel='Pinion roll distance / mm' if en else '小轮展长 / mm')
    fig.colorbar(image, ax=list(axes), label='Pressure / MPa' if en else '压力 / MPa', shrink=.7)
    _save(fig, output, '05_contact_coordinates')
    plt.close(fig)
    metrics = {'pressure_definition': data['definition'], 'plot_language': lang,
               'instant_phase_index': phase_index, 'instant_tooth_pair_index': pair_index,
               'raw_sample_count': len(points), 'raw_sample_peak_pa': float(points[:, 2].max()),
               'interpolated': bool(data['interpolated']),
               'uncovered_display_count': int(np.count_nonzero(~np.isfinite(data['pressure_pa_x_y']))),
               'display_grid_shape_x_y': list(data['pressure_pa_x_y'].shape),
               'contact_roll_bounds_m': data['contact_roll_bounds_m'],
               'pinion_involute_roll_bounds_m': data['pinion_involute_roll_bounds_m'],
               'boundary_display_sample_count': len(data['boundary_display_samples']),
               'boundary_display_definition': data['support_definition'],
               'style_source': 'gear_contact.contact_display：与源工程案例共用',
               'reference_used': False, 'complete_2d_contact_accuracy_verified': False,
               'display_definition': '两轮实际啮合区内的材料坐标显示；原始采样和有限单元支撑以外不填零'}
    write_json(output/'plot_manifest.json', metrics)
    return metrics


def plot_adaptive_convergence(report, output, *, lang='zh'):
    """绘制两轴自适应加密在共同终点处随条带数与相位数的收敛变化。"""
    validate_language(lang)
    en = lang == 'en'
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    plt = _pyplot()
    if en:
        plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial']
    selected = report['selected']
    samples = report['samples']
    space_rows = sorted((s for s in samples if s['phases'] == selected['phases']), key=lambda s: s['strips'])
    phase_rows = sorted((s for s in samples if s['strips'] == selected['strips']), key=lambda s: s['phases'])

    fig, axes = plt.subplots(2, 2, figsize=(11.4, 7.0))
    fig.subplots_adjust(left=.10, right=.97, bottom=.17, top=.86, hspace=.46, wspace=.28)
    metric_specs = (
        ('max_center_pressure_pa', 1e-6, 'Strip-centre peak pressure / MPa' if en else '中心峰压 / MPa'),
        ('te_peak_to_peak_m', 1e6, 'Normal TE peak-to-peak / μm' if en else '法向 TE 峰峰值 / μm'),
    )
    for row_idx, (key, scale, ylabel) in enumerate(metric_specs):
        ax_s = axes[row_idx, 0]
        xs = [r['strips'] for r in space_rows]
        ys = [r['metrics'][key] * scale for r in space_rows]
        ax_s.plot(xs, ys, 'o-', color='#176B91', lw=1.8, ms=5)
        ax_s.set(xlabel='Strips per contact line' if en else '每条接触线条带数', ylabel=ylabel,
                 title=(f'{"a" if row_idx == 0 else "c"}  Strip sweep (phases = {selected["phases"]})'
                        if en else f'{"a" if row_idx == 0 else "c"}  条带加密（固定 {selected["phases"]} 相位）'))
        ax_s.set_xticks(xs)
        ax_s.grid(alpha=.6)

        ax_p = axes[row_idx, 1]
        xp = [r['phases'] for r in phase_rows]
        yp = [r['metrics'][key] * scale for r in phase_rows]
        ax_p.plot(xp, yp, 's-', color='#D47732', lw=1.8, ms=5)
        ax_p.set(xlabel='Mesh phases per cycle' if en else '每周期采样相位数', ylabel=ylabel,
                 title=(f'{"b" if row_idx == 0 else "d"}  Phase sweep (strips = {selected["strips"]})'
                        if en else f'{"b" if row_idx == 0 else "d"}  相位加密（固定 {selected["strips"]} 条带）'))
        ax_p.set_xticks(xp)
        ax_p.grid(alpha=.6)

    status = (('PASSED' if report['passed'] else 'LEVELS EXHAUSTED') if en
              else ('末三级通过' if report['passed'] else '级数已用尽，未通过'))
    tol_pct = report['relative_tolerance'] * 100
    fig.suptitle((f'Adaptive Discretisation Convergence: {status} at {selected["strips"]} strips × {selected["phases"]} phases (rel. tol. {tol_pct:.3g}%)'
                  if en else
                  f'自适应离散收敛检查：{status}（终点 {selected["strips"]} 条带 × {selected["phases"]} 相位，相对容差 {tol_pct:.3g}%）'),
                 fontsize=12)
    note = ('Last two consecutive refinements on both axes are checked against relative + absolute tolerances.\n'
            'Convergence verifies discretisation stability within the tested schedule; it is not a physical test.'
            if en else
            '两轴末三级相邻变化均按相对容差加绝对容差判定。\n'
            '通过仅说明所测级数范围内的离散稳定性，不构成连续解误差上界或实物验证。')
    fig.text(.5, .04, note, ha='center', fontsize=8.2)
    files = _save(fig, output, '08_adaptive_convergence')
    plt.close(fig)
    return [Path(f).name for f in files]
