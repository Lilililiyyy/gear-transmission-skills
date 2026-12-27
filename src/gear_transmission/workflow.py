"""新写工作流：调用保留内核、保存证据、生成中文报告并独立复算全部原数组。"""
from datetime import datetime, timezone
import hashlib
from pathlib import Path
import platform

import numpy as np
import scipy
import gear_contact
from gear_contact import analyze_adaptive, analyze_pair, compare_designs, export_adaptive, export_result
from gear_contact.adaptive import validate_adaptive_settings
from gear_contact.io import write_json

from . import __version__
from .plotting import validate_language
from .protocol import prepare_request, read_json
from .shaft_results import export_shaft_nodes


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def identity():
    """验证实际加载的内核文件，防止同名安装包或后续改动被误认作本快照。"""
    here = Path(__file__).resolve().parent
    manifest = read_json(here / 'kernel_snapshot.json')
    kernel = Path(gear_contact.__file__).resolve().parent
    expected = {k.removeprefix('gear_contact/'): v for k, v in manifest['files'].items()
                if k.startswith('gear_contact/') and k.endswith('.py')}
    actual = {p.relative_to(kernel).as_posix(): sha256(p) for p in sorted(kernel.rglob('*.py'))}
    if actual != expected:
        raise RuntimeError('实际加载的gear_contact与登记快照不一致，请重新安装本项目并核对内核来源')
    from .upstream import snapshot_root
    resources = {name: sha256(snapshot_root()/name) for name in manifest['files']}
    if resources != manifest['files']:
        raise RuntimeError('案例、后处理或对标资源与登记快照不一致，请重新安装完整项目')
    return {'kernel_files': actual, 'snapshot_sha256': sha256(here / 'kernel_snapshot.json'),
            'runtime_resources': resources,
            'workflow_files': {p.name: sha256(p) for p in sorted(here.glob('*.py'))},
            'versions': {'workflow': __version__, 'kernel': gear_contact.__version__,
                         'python': platform.python_version(), 'numpy': np.__version__, 'scipy': scipy.__version__}}


def artifact_hashes(directory):
    directory = Path(directory)
    return {p.relative_to(directory).as_posix(): sha256(p)
            for p in sorted(directory.rglob('*')) if p.is_file() and p != directory / 'run.json'}


def _label(value):
    return str(value).replace('|', '／').replace('\n', ' ').replace('\r', ' ')


def _report(directory, manifest, request, study):
    pressure_definition = '中心压力' if manifest.get('pressure_metric', 'center') == 'center' else '独立端点压力'
    rows = ['# 圆柱齿轮承载接触分析', '',
            '本报告由新写Skill适配流程调用保留的重建计算内核生成。内部采用m、N、Pa、rad和N·m。', '',
            '本次压力指标：'+pressure_definition+'；比较约束、非支配筛选和下表采用同一定义。', '',
            '|方案|工况|扭矩 N·m|TE峰峰值 μm|峰压 MPa|平均法向刚度 N/μm|收敛|',
            '|---|---|---:|---:|---:|---:|---|']
    for record in manifest['cases']:
        s = record['summary']
        rows.append(f"|{_label(record['design'])}|{_label(record['operating_point'])}|{s['torque_n_m']:.8g}|"
                    f"{s['te_peak_to_peak_m']*1e6:.8g}|{record['selected_pressure_pa']*1e-6:.8g}|"
                    f"{s['mean_mesh_stiffness_n_per_m']*1e-6:.8g}|{'是' if s['all_converged'] else '否'}|")
    if study:
        rows += ['', '给定候选与工况集合中的非支配方案：' + '、'.join(map(_label, study.pareto_names)) + '。',
                 '目标为最坏工况TE峰峰值与最大Hertz压力；没有隐含综合权重，不宣称连续全局最优。']
    rows += ['', '## 输入与默认值', '',
             '原请求见request.json，换算后的SI请求见normalized_request.json；每个cases子目录的input.json记录实际求解输入及展开的默认值。', '',
             '本次单位换算：' + str(len(manifest['unit_conversions'])) + '项，具体路径和倍率保存在run.json。', '',
             '内核默认字段：' + ('、'.join(manifest['defaulted_fields']) or '无') + '。']
    rows += ['', '用户提供或明确接受的假设：'] + ['- ' + _label(a) for a in request.get('assumptions', [])]
    rows += ['', '## 结果含义与验证范围', '',
             '- 本次求解完成且各相位达到内核退出条件；这不等于离散收敛或工程精度通过。',
             '- 当前采用' + _label(manifest['cases'][0]['summary']['model_scope']) + '。',
             '- TE为法向接近量，角度TE另存rad；法向刚度为N/m，不能当作扭转刚度。',
             '- 压力为局部Hertz线接触结果；瞬时接触图固定相位与齿对，周期包络不能积分为同时承载面积。',
             '- 本次未执行空间／相位收敛研究、原组件对标或物理试验验证；不输出标准强度或疲劳寿命结论。',
             '- 标准评级需要另外提供对应标准因子及材料限值，不能以LTCA峰压替代标准接触应力。',
             '- 原数组NPZ不含pickle，cell_offsets保留每个相位的变长单元索引；未覆盖区域不能补作确定零压。', '']
    if any('shaft_extrema' in case for case in manifest['cases']):
        rows += ['## 轴系响应峰值', '',
                 '轴系工况的 TE 参考两根轴的扭矩端。法向切线刚度包含轴系柔度。', '',
                 '各项分别取采样相位和节点中最大的三分量向量模长，转角含扭转。节点和相位序号从 0 开始。', '',
                 '|方案|工况|轴|指标|峰值|节点|相位序号|相位（基节周期）|',
                 '|---|---|---|---|---:|---:|---:|---:|']
        metrics = [('translation_m', '位移 μm', 1e6), ('rotation_rad', '转角 mrad', 1e3),
                   ('bearing_reaction_n', '轴承反力 N', 1.)]
        for case in manifest['cases']:
            for member, peaks in case.get('shaft_extrema', {}).items():
                shaft = '小轮轴' if member == 'pinion' else '大轮轴'
                for key, label, scale in metrics:
                    peak = peaks[key]
                    rows.append(f"|{_label(case['design'])}|{_label(case['operating_point'])}|{shaft}|{label}|"
                                f"{peak['value']*scale:.8g}|{peak['node']}|{peak['phase_index']}|{peak['phase']:.8g}|")
        rows += ['', '各工况的 shaft_nodes.csv 保存逐节点分量，diagnostics.json 保存原始诊断，'
                 'arrays.npz 保存条带法向位移。', '']
    rows += ['## 复算', '',
             '运行`gear-design replay 本结果目录 --output 新目录`。程序先验证保存文件和代码身份，再重新求解，',
             '逐项比较全部NPZ数组、活动掩码和汇总指标；replay.json只说明数值复现，不证明物理精度。', '']
    (directory / 'report.md').write_text('\n'.join(rows), encoding='utf-8')


def _strip_timing(value):
    """移除自适应研究记录中的运行耗时字段，保留可确定性复算的数值与状态。"""
    if isinstance(value, dict):
        return {k: _strip_timing(v) for k, v in value.items() if k != 'elapsed_seconds'}
    if isinstance(value, list):
        return [_strip_timing(v) for v in value]
    return value


def _values_close(left, right, *, rtol=1e-10, atol=1e-14):
    if isinstance(left, bool) or isinstance(right, bool):
        return type(left) is type(right) and left == right
    if isinstance(left, (int, float)) and isinstance(right, (int, float)):
        return bool((left == right) or (np.isfinite(left) and np.isfinite(right)
                                        and np.isclose(left, right, rtol=rtol, atol=atol)))
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(_values_close(left[k], right[k], rtol=rtol, atol=atol) for k in left)
    if isinstance(left, list) and isinstance(right, list):
        return len(left) == len(right) and all(_values_close(a, b, rtol=rtol, atol=atol) for a, b in zip(left, right))
    return type(left) is type(right) and left == right


def run_adaptive_request(request, output, *, adaptive_settings=None, plots=False, lang='zh'):
    """执行双轴自适应离散研究，保留原内核归档并支持独立全数组复算。"""
    validate_language(lang)
    prepared = prepare_request(request)
    if prepared['designs'] is not None:
        raise ValueError('自适应离散仅支持单工况，不能与study同时执行')
    merged_settings = prepared['adaptive']
    if adaptive_settings is not None:
        external = validate_adaptive_settings(adaptive_settings)
        if merged_settings is not None and merged_settings != external:
            raise ValueError('请求内的adaptive与--settings同时给定且内容不同，请只保留一份设置')
        merged_settings = external
    if merged_settings is None:
        merged_settings = {}
    else:
        merged_settings = validate_adaptive_settings(merged_settings)
    before = identity()
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    write_json(output / 'request.json', request)
    write_json(output / 'normalized_request.json', prepared['normalized'])
    write_json(output / 'adaptive_settings.json', merged_settings)
    manifest = {'schema': 'gear_ltca_run_v1', 'workflow_kind': 'cylindrical_adaptive_v1',
                'status': 'running', 'analysis_completed': False,
                'created_utc': datetime.now(timezone.utc).isoformat(), 'identity': before,
                'plots': plots, 'plot_language': lang,
                'pressure_metric': prepared['pressure_metric'],
                'unit_conversions': prepared['conversions'], 'defaulted_fields': prepared['defaults'],
                'validation': {'numerical_replay': '尚未复算', 'discretization_converged': None,
                               'vendor_comparison': '本次未执行', 'physical_validation': False}, 'cases': []}
    write_json(output / 'run.json', manifest)
    try:
        options = dict(prepared['kwargs'])
        for levels_key, count_key in (('space_levels', 'strips'), ('phase_levels', 'phases')):
            if merged_settings.get(levels_key) is not None:
                options.pop(count_key, None)
        adaptive_study = analyze_adaptive(prepared['pair'], **options, **merged_settings)
        export_adaptive(adaptive_study, output / 'adaptive')
        final_result = adaptive_study.result
        relative = 'adaptive/final'
        record = {'directory': relative, 'design': '当前方案', 'operating_point': '给定工况',
                  'summary': final_result.summary,
                  'selected_pressure_pa': final_result.summary['max_pressure_pa']}
        if 'shaft_system' in final_result.inputs:
            record['shaft_extrema'] = export_shaft_nodes(final_result, output / relative / 'shaft_nodes.csv')
        manifest['cases'].append(record)
        manifest['adaptive_passed'] = bool(adaptive_study.passed)
        manifest['adaptive_status'] = adaptive_study.report['status']
        manifest['selected_discretization'] = adaptive_study.report['selected']
        manifest['validation']['discretization_converged'] = bool(adaptive_study.passed)
        if plots:
            from .plotting import plot_adaptive_convergence, plot_result
            manifest['plot_definitions'] = plot_result(final_result, output / 'plots', lang=lang)
            manifest['adaptive_plot_files'] = plot_adaptive_convergence(adaptive_study.report, output / 'plots', lang=lang)
        if identity() != before:
            raise RuntimeError('运行期间源码或依赖版本发生变化，本次结果不能标记可复现完成')
        manifest.update(status='completed', analysis_completed=True)
        selected = adaptive_study.report['selected']
        verdict = '末三级相邻变化通过' if adaptive_study.passed else '级数用尽，末三级未通过'
        rows = ['# 圆柱齿轮自适应离散分析', '',
                '本报告由新写Skill适配流程调用保留内核 `analyze_adaptive` 生成。内部采用 m、N、Pa、rad 和 N·m。', '',
                f"离散判定：**{verdict}**（`status={adaptive_study.report['status']}`）。"
                f"共同终点：{selected['strips']} 条带 × {selected['phases']} 相位。", '',
                f"终点指标：TE 峰峰值 {final_result.summary['te_peak_to_peak_m']*1e6:.8g} μm，"
                f"中心峰压 {final_result.summary['max_pressure_pa']*1e-6:.8g} MPa，"
                f"平均法向刚度 {final_result.summary['mean_mesh_stiffness_n_per_m']*1e-6:.8g} N/μm。", '',
                '完整逐轮加密表见 `adaptive/report.md` 与 `adaptive/study.json`，终点原数组见 `adaptive/final/arrays.npz`。', '',
                '## 复算', '',
                '运行 `gear-design replay 本结果目录 --output 新目录`。程序验证全部文件哈希和代码身份后，',
                '重新执行双轴自适应求解，比较 `adaptive/study.json`（忽略运行耗时）和终点全部 NPZ 数组。', '']
        (output / 'report.md').write_text('\n'.join(rows), encoding='utf-8')
    except Exception as error:
        manifest.update(status='failed', analysis_completed=False,
                        error={'type': type(error).__name__, 'message': str(error)})
        raise
    finally:
        manifest['artifacts'] = artifact_hashes(output)
        write_json(output / 'run.json', manifest)
    return manifest


def run_request(request, output, *, plots=False, lang='zh'):
    """执行任意已支持参数的请求；输出目录须为新目录，异常保留失败状态。"""
    validate_language(lang)
    if request.get('schema_version') == 1 and 'analysis' in request and 'loading' in request:
        from .case_workflow import run_case_request
        return run_case_request(request, output, plots=plots, lang=lang)
    prepared = prepare_request(request)
    if prepared['adaptive'] is not None:
        return run_adaptive_request(request, output, plots=plots, lang=lang)
    before = identity()
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    write_json(output / 'request.json', request)
    write_json(output / 'normalized_request.json', prepared['normalized'])
    manifest = {'schema': 'gear_ltca_run_v1', 'status': 'running', 'analysis_completed': False,
                'created_utc': datetime.now(timezone.utc).isoformat(), 'identity': before, 'plots': plots,
                'plot_language': lang,
                'pressure_metric': prepared['pressure_metric'],
                'unit_conversions': prepared['conversions'], 'defaulted_fields': prepared['defaults'],
                'validation': {'numerical_replay': '尚未复算', 'discretization_converged': None,
                               'vendor_comparison': '本次未执行', 'physical_validation': False}, 'cases': []}
    write_json(output / 'run.json', manifest)
    try:
        study = None
        selected_pressures = {}
        if prepared['designs'] is None:
            result = analyze_pair(prepared['pair'], **prepared['kwargs'])
            results = [('当前方案', '给定工况', result)]
        else:
            study = compare_designs(prepared['pair'], prepared['designs'],
                    operating_points=prepared['points'], pressure_limit_pa=prepared['pressure_limit_pa'],
                    pressure_metric=prepared['pressure_metric'],
                    **prepared['kwargs'])
            write_json(output / 'study.json', study.to_dict())
            selected_pressures = {(row['design'], row['operating_point']): row['max_pressure_mpa']*1e6
                                  for row in study.rows}
            results = [(design, point, result) for design, points in study.results.items()
                       for point, result in points.items()]
        for index, (design, point, result) in enumerate(results, 1):
            relative = f'cases/case_{index:03d}'
            export_result(result, output / relative)
            manifest['cases'].append({'directory': relative, 'design': design, 'operating_point': point,
                                      'summary': result.summary,
                                      'selected_pressure_pa': selected_pressures.get((design, point), result.summary['max_pressure_pa'])})
            if 'shaft_system' in result.inputs:
                manifest['cases'][-1]['shaft_extrema'] = export_shaft_nodes(result, output / relative / 'shaft_nodes.csv')
            if not result.summary['all_converged']:
                raise ArithmeticError(f'第{index}个求解含未收敛相位，结果不能标记完成')
        if plots:
            from .plotting import (plot_contact_pass_comparison_localized, plot_cycles,
                                   plot_design_study_localized, plot_result)
            if study is None:
                manifest['plot_definitions'] = plot_result(results[0][2], output / 'plots', lang=lang)
            else:
                plot_design_study_localized(study, output / 'plots/study', lang=lang)
                for case, (_, _, result) in zip(manifest['cases'], results):
                    case['plot_definitions'] = plot_result(result, output / case['directory'] / 'plots', lang=lang)
                for index, point in enumerate(prepared['points'], 1):
                    candidates = {name: values[point.name] for name, values in study.results.items()}
                    plot_cycles(candidates, output / f'plots/point_{index:03d}', lang=lang)
                    plot_contact_pass_comparison_localized(candidates, output / f'plots/point_{index:03d}', lang=lang)
        if identity() != before:
            raise RuntimeError('运行期间源码或依赖版本发生变化，本次结果不能标记可复现完成')
        manifest.update(status='completed', analysis_completed=True)
        _report(output, manifest, request, study)
    except Exception as error:
        manifest.update(status='failed', analysis_completed=False,
                        error={'type': type(error).__name__, 'message': str(error)})
        raise
    finally:
        manifest['artifacts'] = artifact_hashes(output)
        write_json(output / 'run.json', manifest)
    return manifest


def _verified_run(directory):
    directory = Path(directory).resolve()
    manifest = read_json(directory / 'run.json')
    if manifest.get('schema') != 'gear_ltca_run_v1' or manifest.get('status') != 'completed':
        raise ValueError('仅允许复算已完成的gear_ltca_run_v1结果')
    if not manifest.get('artifacts') or artifact_hashes(directory) != manifest['artifacts']:
        raise ValueError('保存的结果文件已变化或缺失，不能将其作为有效复算参照')
    if manifest['identity'] != identity():
        raise ValueError('当前源码／数值环境与原运行身份不一致，不能声明同环境复现')
    if not manifest.get('cases'):
        raise ValueError('原运行没有求解记录')
    for case in manifest['cases']:
        relative = Path(case['directory'])
        if relative.is_absolute() or not (directory / relative).resolve().is_relative_to(directory):
            raise ValueError('原求解记录路径超出结果目录')
    return directory, manifest


def _compare_arrays(reference, current):
    """比较解压后的全部数组，忽略NPZ容器时间戳；离散索引与掩码要求精确一致。"""
    rows = []
    with np.load(reference, allow_pickle=False) as a, np.load(current, allow_pickle=False) as b:
        if set(a.files) != set(b.files):
            raise ValueError('复算数组字段集合变化')
        for name in sorted(a.files):
            left, right = a[name], b[name]
            atol = 1e-14
            if name.endswith('_pa'):
                atol = 1e-3
            elif name.endswith('_n_per_m'):
                atol = 1e-3
            elif name.endswith('_n'):
                atol = 1e-9
            exact = left.dtype.kind in 'biu'
            passed = left.shape == right.shape and left.dtype == right.dtype
            passed = bool(passed and (np.array_equal(left, right) if exact else
                                      np.allclose(left, right, rtol=1e-10, atol=atol, equal_nan=False)))
            delta = None
            if left.shape == right.shape:
                left_float, right_float = left.astype(float), right.astype(float)
                finite = np.isfinite(left_float) & np.isfinite(right_float)
                # 同号无穷值可一致，但不能直接相减；不匹配的非有限值保留无法量化状态。
                if np.all(finite | (left_float == right_float)):
                    delta = float(np.max(np.abs(left_float[finite] - right_float[finite]), initial=0.0))
            rows.append({'name': name, 'shape': list(left.shape), 'passed': passed,
                         'maximum_absolute_difference': delta, 'exact_required': exact,
                         'absolute_tolerance': 0 if exact else atol, 'relative_tolerance': 0 if exact else 1e-10})
    return rows


def replay_run(directory, output, *, plots=False, lang=None):
    """先校验已保存输入与证据，再实际重新调用内核；不读取冻结数组作为求解响应。"""
    directory, reference = _verified_run(directory)
    plot_lang = validate_language(reference.get('plot_language', 'zh') if lang is None else lang)
    output = Path(output).resolve()
    if output.is_relative_to(directory) or directory.is_relative_to(output):
        raise ValueError('复算目录与原结果目录不能互相包含')
    # 原案例在 --plots 时同时计算三个敏感性方案；复算须保留相同求解集合。
    kind = reference.get('workflow_kind')
    request = read_json(directory / 'request.json')
    if kind == 'cylindrical_case_v1':
        from .case_workflow import run_case_request
        full_plots = reference['plots'] and reference.get('plot_scope') != 'main_only'
        current = run_case_request(request, output, plots=plots or full_plots,
                                   main_plots_only=plots and not full_plots, lang=plot_lang)
    elif kind == 'cylindrical_adaptive_v1':
        settings = read_json(directory / 'adaptive_settings.json')
        current = run_adaptive_request(request, output, adaptive_settings=settings, plots=plots, lang=plot_lang)
    else:
        current = run_request(request, output, plots=plots, lang=plot_lang)
    records = []
    if len(current['cases']) != len(reference['cases']):
        raise ValueError('复算求解数量与原记录不同')
    for previous, repeated in zip(reference['cases'], current['cases']):
        relative = previous['directory']
        rows = _compare_arrays(directory / relative / 'arrays.npz', output / relative / 'arrays.npz')
        summary_passed = previous['summary'].keys() == repeated['summary'].keys()
        for key, value in previous['summary'].items():
            other = repeated['summary'].get(key)
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                summary_passed &= bool(np.isclose(value, other, rtol=1e-10, atol=1e-14))
            else:
                summary_passed &= value == other
        saved_input = read_json(directory / relative / 'input.json')
        input_passed = saved_input == read_json(output / relative / 'input.json')
        shaft_passed = True
        if 'shaft_system' in saved_input:
            saved = read_json(directory / relative / 'diagnostics.json')
            recalculated = read_json(output / relative / 'diagnostics.json')
            shaft_passed = ([phase['shaft_bearing'] for phase in saved['elasticity']] ==
                            [phase['shaft_bearing'] for phase in recalculated['elasticity']]
                            and previous['shaft_extrema'] == repeated['shaft_extrema'])
        records.append({'directory': relative, 'input_equal': input_passed, 'summary_passed': bool(summary_passed),
                        'arrays': rows, 'passed': bool(input_passed and summary_passed and shaft_passed
                                                      and all(r['passed'] for r in rows))})
        if 'shaft_system' in saved_input:
            records[-1]['shaft_diagnostics_equal'] = shaft_passed
    study_passed = (read_json(directory / 'study.json') == read_json(output / 'study.json')
                    if (directory / 'study.json').exists() else not (output / 'study.json').exists())
    adaptive_passed = True
    if kind == 'cylindrical_adaptive_v1':
        adaptive_passed = _values_close(
            _strip_timing(read_json(directory / 'adaptive/study.json')),
            _strip_timing(read_json(output / 'adaptive/study.json')))
    strength_passed = reference.get('strength') == current.get('strength')
    pressure_selection_passed = reference.get('pressure_metric') == current.get('pressure_metric') and all(
        previous.get('selected_pressure_pa') == repeated.get('selected_pressure_pa')
        for previous, repeated in zip(reference['cases'], current['cases']))
    result = {'schema': 'gear_ltca_replay_v1', 'reference_run_sha256': sha256(directory / 'run.json'),
              'passed': (all(r['passed'] for r in records) and study_passed and adaptive_passed
                         and strength_passed and pressure_selection_passed),
              'study_equal': study_passed, 'strength_equal': strength_passed,
              'pressure_selection_equal': pressure_selection_passed,
              'cases': records, 'scope': '同源码与数值环境的独立重新求解和全数组复现，不构成工程精度验证'}
    if kind == 'cylindrical_adaptive_v1':
        result['adaptive_study_equal'] = adaptive_passed
    write_json(output / 'replay.json', result)
    current['validation']['numerical_replay'] = '通过' if result['passed'] else '失败'
    current['artifacts'] = artifact_hashes(output)
    write_json(output / 'run.json', current)
    return result
