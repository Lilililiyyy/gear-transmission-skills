"""读取扭转试次、设置及来源，导出时序、分支与独立留验报告。"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import tempfile

from . import __version__
from .torsion_trials import ENCODERS, describe_torsion_trial, normalize_torsion_trial, verify_torsion_trials


def _read_csv(content, mapping):
    allowed = {'time_s', 'torque_n_m', 'phase', *ENCODERS.values()}
    if not isinstance(mapping, dict) or set(mapping)-allowed or not {'time_s', 'torque_n_m'} <= set(mapping):
        raise ValueError('CSV列映射须包含time_s与torque_n_m，可附编码器和phase')
    if not all(isinstance(name, str) and name for name in mapping.values()) or len(
            set(mapping.values())) != len(mapping):
        raise ValueError('CSV列映射要求互异的列名')
    reader = csv.DictReader(io.StringIO(content.decode('utf-8-sig'), newline=''))
    if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)) or not (
            set(mapping.values()) <= set(reader.fieldnames)):
        raise ValueError('源CSV缺少指定的列或存在重复表头')
    rows = []
    for row in reader:
        try:
            if None in row:
                raise ValueError('数据列多于表头')
            rows.append({key: row[column] if key == 'phase' else float(row[column])
                         for key, column in mapping.items()})
        except (TypeError, ValueError) as error:
            raise ValueError(f'CSV第{reader.line_num}行存在无法读取的数值或长度异常') from error
    return rows


def _write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+'\n',
                    encoding='utf-8', newline='\n')


def _write_csv(path, rows):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def run_torsion_trial_study(study_file, output, *, source_dir=None, plots=None):
    """按配置复算，保留原信号文件哈希与逐点来源行号。"""
    study_file, output = Path(study_file), Path(output)
    root = study_file.parent if source_dir is None else Path(source_dir)
    study_content = study_file.read_bytes()
    study = json.loads(study_content)
    required = {'zero_torque_band_n_m', 'absolute_torque_window_n_m', 'trials'}
    if (not isinstance(study, dict) or set(study)-required-{'verification_limit_rad'}
            or not required <= set(study) or not isinstance(study['trials'], list) or not study['trials']):
        raise ValueError('研究配置须给出零扭矩带、承载窗口和至少一个试次')
    by_role = {'audit': [], 'fit': [], 'verification': []}
    inputs = {'study_file_sha256': hashlib.sha256(study_content).hexdigest(), 'trials': []}
    descriptions, rows = [], []
    used = set()
    for entry in study['trials']:
        required = {'role', 'metadata', 'csv', 'columns'}
        if not isinstance(entry, dict) or not required <= set(entry) or set(entry)-required-{'sha256'}:
            raise ValueError('试次须给出role、metadata、csv和columns，可附原字节sha256')
        role = entry['role']
        if role not in by_role:
            raise ValueError('试次role须为audit、fit或verification')
        path = root/entry['csv']
        if any(p.resolve().is_relative_to(output.resolve()) for p in (study_file, path)):
            raise ValueError('结果目录须位于输入文件所在目录之外或其单独的子目录')
        content = path.read_bytes()
        digest = hashlib.sha256(content).hexdigest()
        if 'sha256' in entry and entry['sha256'] != digest:
            raise ValueError(f'源CSV的SHA-256不符：{path.name}')
        trial = normalize_torsion_trial(_read_csv(content, entry['columns']), entry['metadata'],
            zero_torque_band_n_m=study['zero_torque_band_n_m'])
        identifier = trial['metadata']['trial_id']
        if identifier in used:
            raise ValueError(f'试次ID重复：{identifier}')
        used.add(identifier)
        by_role[role].append(trial)
        inputs['trials'].append({'trial_id': identifier, 'role': role, 'file': path.name, 'sha256': digest})
        description = describe_torsion_trial(trial, absolute_torque_window_n_m=study['absolute_torque_window_n_m'])
        descriptions.append({'role': role, 'metadata': trial['metadata'], **description})
        rows.extend({'trial_id': identifier, 'role': role, **row} for row in trial['samples'])

    verification = None
    if by_role['fit'] or by_role['verification']:
        if 'verification_limit_rad' not in study:
            raise ValueError('配置留验时须给出角误差限值verification_limit_rad')
        verification = verify_torsion_trials(by_role['fit'], by_role['verification'],
            absolute_torque_window_n_m=study['absolute_torque_window_n_m'],
            verification_limit_rad=study['verification_limit_rad'])
    predictions = []
    if verification:
        for phase, result in verification['by_phase'].items():
            predictions.extend({'phase': phase, **row} for row in result.pop('samples'))
    summary = {'version': __version__, 'trials': descriptions, 'verification': verification,
               'inputs': inputs}
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.torsion_trial_', dir=output.parent) as temporary:
        draft = Path(temporary)
        _write_json(draft/'summary.json', summary)
        _write_csv(draft/'normalized.csv', rows)
        if predictions:
            _write_csv(draft/'fit_and_verification.csv', predictions)
        if plots:
            from .torsion_trial_plot import plot_trial
            first = (by_role['audit'] or by_role['fit'])[0]
            description = next(item for item in descriptions
                               if item['trial_id']==first['metadata']['trial_id'])
            for lang in ('zh', 'en') if plots == 'both' else (plots,):
                plot_trial(first, description, draft/f'trial_{lang}', lang)
        paths = sorted(draft.iterdir())
        _write_json(draft/'manifest.json', {'inputs': inputs, 'files': {
            path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in paths}})
        output.mkdir(parents=True, exist_ok=True)
        for path in paths+[draft/'manifest.json']:
            path.replace(output/path.name)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study', type=Path, required=True, help='试次及列映射JSON')
    parser.add_argument('--source-dir', type=Path, help='源CSV根目录，默认使用试次配置所在目录')
    parser.add_argument('--output', type=Path, required=True, help='导出目录')
    parser.add_argument('--plots', choices=('zh', 'en', 'both'), help='首条描述试次或拟合试次的分支图')
    args = parser.parse_args()
    try:
        result = run_torsion_trial_study(args.study, args.output,
            source_dir=args.source_dir, plots=args.plots)
    except (ValueError, TypeError, KeyError, RuntimeError, OSError, ImportError) as error:
        parser.exit(2, f'扭转试次处理失败：{error}\n')
    verification = result['verification']
    print(json.dumps({'试次数': len(result['trials']),
                      '独立留验通过': None if verification is None else verification['within_limit']},
                     ensure_ascii=False))
    return 0 if verification is None or verification['within_limit'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
