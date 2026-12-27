"""归档双向扭转原始试次，区分试验边界、加载历史与留验资格。"""
from collections import Counter
import hashlib
import json

import numpy as np

from .torsion_calibration import FLANKS, _error_metrics, _finite, calibrate_torsion


PHASES = ('loading', 'unloading', 'hold', 'transition')
ENCODERS = {'input': 'input_encoder_rad', 'output': 'output_encoder_rad'}
SETUP_FIELDS = ('specimen_id', 'setup_id', 'angle_reference_id', 'locked_port', 'gear_ratio',
                'torque_source', 'torque_polarity', 'encoder_polarity', 'fixture_compliance_rad_per_n_m',
                'fixture_calibration_ref', 'data_kind')


def _nonempty(value, name):
    if not isinstance(value, str) or not value.strip() or value != value.strip():
        raise ValueError(f'{name}须为非空文字且首尾无空格')


def _sign(value, name):
    if type(value) is not int or value not in (-1, 1):
        raise ValueError(f'{name}只能为+1或−1')
    return value


def _window(values):
    if not isinstance(values, (list, tuple)) or len(values) != 2:
        raise ValueError('扭矩幅值窗口须有两个端点')
    low, high = (_finite(value, '扭矩幅值窗口N·m') for value in values)
    if not 0 < low < high:
        raise ValueError('扭矩幅值窗口须满足0<下限<上限')
    return low, high


def _config(metadata):
    required = {'trial_id', 'source_ref', *SETUP_FIELDS}
    if not isinstance(metadata, dict) or set(metadata) != required:
        raise ValueError(f'试次元数据字段须为{", ".join(sorted(required))}')
    for name in ('trial_id', 'source_ref', 'specimen_id', 'setup_id', 'angle_reference_id'):
        _nonempty(metadata[name], name)
    ratio = _finite(metadata['gear_ratio'], '速比')
    port = metadata['locked_port']
    source = metadata['torque_source']
    kind = metadata['data_kind']
    if ratio <= 1 or port not in ENCODERS:
        raise ValueError('速比须大于1，锁止端须为input或output')
    if source not in ('command', 'measured_reaction') or kind not in ('bench', 'synthetic'):
        raise ValueError('扭矩来源须为command或measured_reaction，数据类别须为bench或synthetic')
    torque_sign = _sign(metadata['torque_polarity'], '扭矩极性')
    signs = metadata['encoder_polarity']
    moving = 'output' if port == 'input' else 'input'
    if not isinstance(signs, dict) or moving not in signs or set(signs)-set(ENCODERS):
        raise ValueError('须声明活动端编码器极性，可同时提供锁止端编码器以修正其实际位移')
    encoder_signs = {name: _sign(value, name+'端编码器极性') for name, value in signs.items()}
    fixture = metadata['fixture_compliance_rad_per_n_m']
    fixture_ref = metadata['fixture_calibration_ref']
    if fixture is None:
        if fixture_ref is not None:
            raise ValueError('夹具柔度未知时，夹具标定来源须为null')
    else:
        fixture = _finite(fixture, '输出侧夹具柔度rad/(N·m)')
        _nonempty(fixture_ref, '夹具标定来源')
        if fixture < 0:
            raise ValueError('夹具柔度必须非负')
    return ratio, source, torque_sign, encoder_signs, fixture


def normalize_torsion_trial(samples, metadata, *, zero_torque_band_n_m):
    """保留整次试验的时序，并统一到有符号输出等效转矩和相对角。

    扭矩列已按输出侧N·m给出，极性用于转为与相对角同向的承载量。
    角度定义为θ输入/i−θ输出。缺失的锁止端角度按0计算。
    实测反力试次须显式标注阶段，指令曲线可按扭矩幅值增减分类。
    """
    ratio, source, torque_sign, encoder_signs, fixture = _config(metadata)
    band = _finite(zero_torque_band_n_m, '零扭矩带N·m')
    if band < 0 or not isinstance(samples, list) or not samples:
        raise ValueError('零扭矩带必须非负，采样须为非空列表')
    columns = ('time_s', 'torque_n_m', *(ENCODERS[key] for key in sorted(encoder_signs)))
    required = set(columns)
    have_phase = isinstance(samples[0], dict) and 'phase' in samples[0]
    if source == 'measured_reaction' and not have_phase:
        raise ValueError('实测反力数据须用控制记录或人工标注加载与卸载阶段')
    if have_phase:
        required.add('phase')
    rows, fingerprint = [], hashlib.sha256()
    last_time, last_torque = None, None
    for index, raw in enumerate(samples, 1):
        if not isinstance(raw, dict) or set(raw) != required:
            raise ValueError(f'第{index}条字段不符，须为{", ".join(sorted(required))}')
        record = {name: _finite(raw[name], name) for name in columns}
        time = record['time_s']
        if last_time is not None and time <= last_time:
            raise ValueError(f'第{index}条的时间必须严格递增')
        torque = torque_sign*record['torque_n_m']
        angle = _finite(encoder_signs.get('input', 0)*record.get('input_encoder_rad', 0)/ratio-
                        encoder_signs.get('output', 0)*record.get('output_encoder_rad', 0), '输出侧相对角rad')
        raw_phase = raw.get('phase')
        if have_phase and raw_phase not in PHASES:
            raise ValueError(f'第{index}条的phase须为{", ".join(PHASES)}')
        if abs(torque) <= band:
            phase = 'transition'
        elif have_phase:
            phase = raw_phase
        elif last_torque is None or torque*last_torque < 0:
            phase = 'transition'
        else:
            delta = abs(torque)-abs(last_torque)
            phase = 'loading' if delta > 1e-9 else 'unloading' if delta < -1e-9 else 'hold'
        corrected = None if fixture is None else _finite(angle-fixture*torque, '夹具修正角rad')
        # 内容指纹排除时标、试次名和阶段标签，防止同一测量信号改名后参与留验。
        fingerprint.update(json.dumps(list(record.values())[1:], separators=(',', ':')).encode('ascii')+b'\n')
        rows.append({'source_row': index, 'time_s': time, 'output_torque_n_m': torque,
            'relative_angle_rad': angle, 'fixture_corrected_angle_rad': corrected,
            'flank': 'positive' if torque > band else 'negative' if torque < -band else None,
            'phase': phase, 'raw_phase': raw_phase})
        last_time, last_torque = time, torque
    return {'metadata': {**metadata, 'encoder_polarity': encoder_signs}, 'samples': rows,
            'signal_sha256': fingerprint.hexdigest(), 'zero_torque_band_n_m': band,
            'phase_method': 'declared' if have_phase else 'command_magnitude_difference'}


def describe_torsion_trial(trial, *, absolute_torque_window_n_m):
    """在单个试次内描述同工作面加载与卸载的斜率和匹配扭矩角差。"""
    low, high = _window(absolute_torque_window_n_m)
    rows = trial['samples']
    correct = trial['metadata']['fixture_compliance_rad_per_n_m'] is not None
    field = 'fixture_corrected_angle_rad' if correct else 'relative_angle_rad'
    fits, separations = {}, {}
    for flank in FLANKS:
        grouped = {}
        fits[flank] = {}
        for phase in PHASES[:2]:
            selected = [row for row in rows if row['flank']==flank and row['phase']==phase
                        and low <= abs(row['output_torque_n_m']) <= high]
            torque = [row['output_torque_n_m'] for row in selected]
            angle = [row[field] for row in selected]
            grouped[phase] = {}
            for t, a in zip(torque, angle):
                grouped[phase].setdefault(t, []).append(a)
            entry = {'sample_count': len(torque), 'distinct_torques': len(set(torque)),
                     'stiffness_n_m_per_rad': None, 'rmse_rad': None}
            if len(set(torque)) >= 3:
                slope, offset = np.polyfit(torque, angle, 1)
                entry['rmse_rad'] = _error_metrics(np.array(angle)-(slope*np.array(torque)+offset))['rmse_rad']
                if slope > 0 and np.isfinite(1/slope):
                    entry['stiffness_n_m_per_rad'] = float(1/slope)
            fits[flank][phase] = entry
        choices = []
        for t in sorted(grouped['loading'].keys() & grouped['unloading'].keys()):
            gap = float(np.mean(grouped['unloading'][t])-np.mean(grouped['loading'][t]))
            choices.append({'signed_torque_n_m': t, 'unloading_minus_loading_rad': gap})
        maximum = max(choices, key=lambda row: abs(row['unloading_minus_loading_rad']), default=None)
        separations[flank] = {'matched_torques': len(choices), 'largest_absolute_gap': maximum}
    return {'trial_id': trial['metadata']['trial_id'], 'sample_count': len(rows),
            'phase_counts': dict(Counter(row['phase'] for row in rows)), 'angle_field': field,
            'phase_fits': fits, 'same_torque_separation': separations,
            'phase_method': trial['phase_method'], 'signal_sha256': trial['signal_sha256'],
            'absolute_torque_window_n_m': [low, high], 'evidence': 'one_trial_description'}


def verify_torsion_trials(fit_trials, verification_trials, *, absolute_torque_window_n_m, verification_limit_rad):
    """按整试次留验。只在同一试验配置下分别比较加载和卸载分支。"""
    fit_trials, verification_trials = list(fit_trials), list(verification_trials)
    if not fit_trials or not verification_trials:
        raise ValueError('拟合和留验都需要至少一个完整试次')
    all_trials = fit_trials+verification_trials
    ids = [trial['metadata']['trial_id'] for trial in all_trials]
    signals = [trial['signal_sha256'] for trial in all_trials]
    if len(set(ids)) != len(ids) or len(set(signals)) != len(signals):
        raise ValueError('拟合与留验的试次ID及原始信号必须独立')
    reference = all_trials[0]['metadata']
    if any(any(trial['metadata'][key] != reference[key] for key in SETUP_FIELDS)
           for trial in all_trials[1:]):
        raise ValueError('试次的样机、锁止端、角度基准、测量口径与夹具标定须相同')
    if len({trial['zero_torque_band_n_m'] for trial in all_trials}) != 1:
        raise ValueError('试次须采用一致的零扭矩带')
    if reference['torque_source'] != 'measured_reaction' or reference['fixture_compliance_rad_per_n_m'] is None:
        raise ValueError('独立留验须有实测反力扭矩和有来源的已知夹具柔度，指令或未知值可作单次描述')
    low, high = _window(absolute_torque_window_n_m)

    def flat(trials, phase):
        return [{'run_id': trial['metadata']['trial_id'], 'flank': row['flank'],
                 'torque_n_m': row['output_torque_n_m'], 'angle_rad': row['relative_angle_rad']}
                for trial in trials for row in trial['samples'] if row['phase']==phase
                and row['flank'] is not None and low <= abs(row['output_torque_n_m']) <= high]

    by_phase = {}
    for phase in PHASES[:2]:
        try:
            by_phase[phase] = calibrate_torsion(flat(fit_trials, phase), flat(verification_trials, phase),
                absolute_torque_window_n_m=[low, high], verification_limit_rad=verification_limit_rad,
                fixture_compliance_rad_per_n_m=reference['fixture_compliance_rad_per_n_m'])
        except ValueError as error:
            raise ValueError(f'{phase}阶段：{error}') from error
    return {'data_kind': reference['data_kind'], 'specimen_id': reference['specimen_id'],
            'fit_trial_ids': [trial['metadata']['trial_id'] for trial in fit_trials],
            'verification_trial_ids': [trial['metadata']['trial_id'] for trial in verification_trials],
            'by_phase': by_phase,
            'within_limit': all(result['verification']['within_limit'] for result in by_phase.values()),
            'evidence': 'measured_repeatability' if reference['data_kind']=='bench' else 'synthetic_replay'}
