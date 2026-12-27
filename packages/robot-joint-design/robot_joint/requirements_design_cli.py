"""从需求JSON搜索NGW方案，导出候选、可复算输入和参数级工程交付。"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import tempfile

from .design_envelope import constraint_margins
from .engineering import export_engineering_parameters
from .io import _write, export_joint
from .requirements_design import design_joint_from_requirements


def _write_candidates(path, rows):
    names = ('candidate_id', 'evaluation_rank', 'status', 'reasons', 'ratio', 'ratio_error',
             'sun_teeth', 'planet_teeth', 'ring_teeth', 'planet_count', 'module_m', 'face_width_m',
             'outer_diameter_m', 'axial_stack_m', 'gear_blank_mass_kg', 'carrier_pitch_circle_diameter_m',
             'sun_root_to_bore_wall_m', 'planet_root_to_bore_wall_m', 'adjacent_planet_tip_gap_m',
             'minimum_transverse_contact_ratio', 'pin_support_span_m',
             'maximum_contact_pressure_pa', 'minimum_output_torsional_stiffness_n_m_per_rad',
             'maximum_angle_budget_rad', 'maximum_load_share_factor', 'maximum_motor_temperature_k',
             'maximum_gear_temperature_k')
    with path.open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=names, extrasaction='ignore', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({**row, **row['stage'], **(row['package'] or {}),
                             **(row['calculation'] or {}), 'reasons':' | '.join(row['reasons'])})


def export_requirement_design(requirements, outcome, output, *, full_selected=False):
    """保存正式候选、需求输入、选中方案和包络接口参数。"""
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.requirement_design_', dir=output.parent) as temporary:
        draft = Path(temporary)
        selected = outcome['selected_result']
        _write(draft/'requirements.json', requirements)
        _write(draft/'selection.json', {key: value for key, value in outcome.items()
                                      if key not in ('selected_result','candidates')})
        _write(draft/'selected_input.json', selected.inputs if selected is not None else None)
        _write(draft/'selected_margins.json', constraint_margins(selected) if selected is not None else None)
        _write_candidates(draft/'candidates.csv', outcome['candidates'])
        if selected is not None:
            details = outcome['selected']
            p = requirements['package']
            _write(draft/'assembly_envelope.json', {
                'scope':'名义接口和空间预留，原点位于电机轴向输入端。轴向区间为非重叠占位预算。',
                'coordinate':'同轴z，尺寸m',
                'diameter_limits_m':p['max_outer_diameter_m'],
                'axial_limit_m':p['max_axial_stack_m'],
                'package_metrics':details['package'],
                'interface_bores_m':{name:p[key] for name,key in (('sun','sun_bore_diameter_m'),
                    ('planet','planet_bore_diameter_m'))},
                'motor_z_interval_m':[0,p['motor_length_m']],
                'gears_z_interval_m':[p['motor_length_m'],p['motor_length_m']+selected.inputs['stage']['face_width_m']],
                'non_gear_reserve_axial_m':p['non_gear_axial_reserve_m'],
                'open_interfaces':['电机联接与强度','输出支承与配合','轮缘及壳体、行星架强度与柔度',
                                   '齿轮制造齿廓及根部','公差、润滑及试验']})
            export_engineering_parameters(selected, draft)
            if full_selected:
                export_joint(selected, draft/'selected_full')
        files = {path.relative_to(draft).as_posix():hashlib.sha256(path.read_bytes()).hexdigest()
                 for path in sorted(draft.rglob('*')) if path.is_file()}
        _write(draft/'manifest.json', {'status':outcome['status'], 'files':files})
        output.mkdir(parents=True, exist_ok=True)
        publication = output/'manifest.json'
        if publication.is_file():
            previous = json.loads(publication.read_text(encoding='utf-8')).get('files', {})
            for name in previous.keys()-files.keys():
                old = output/name
                if (old.resolve().is_relative_to(output.resolve()) and old.is_file()
                        and hashlib.sha256(old.read_bytes()).hexdigest()==previous[name]):
                    old.unlink()
        for name in list(files)+['manifest.json']:
            target = output/name
            target.parent.mkdir(parents=True, exist_ok=True)
            (draft/name).replace(target)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('requirements', type=Path, help='单级NGW设计需求JSON')
    parser.add_argument('--output', type=Path, required=True, help='候选及工程输出目录')
    parser.add_argument('--full-selected', action='store_true', help='同时导出所选工况的完整接触数组')
    args = parser.parse_args()
    if args.requirements.resolve().is_relative_to(args.output.resolve()):
        parser.error('输出目录不能包含原需求文件')
    try:
        requirements = json.loads(args.requirements.read_text(encoding='utf-8'))
        outcome = design_joint_from_requirements(requirements)
        export_requirement_design(requirements, outcome, args.output, full_selected=args.full_selected)
    except (ValueError, TypeError, KeyError, RuntimeError, OSError) as error:
        parser.exit(2, f'需求设计失败：{error}\n')
    selected = outcome['selected']
    print(json.dumps({'状态':outcome['status'], '候选数':outcome['candidate_count'],
        '完整校核数':outcome['evaluated_count'], '所选方案':selected['candidate_id'] if selected else None},
        ensure_ascii=False))
    return 0 if selected else 1


if __name__ == '__main__':
    raise SystemExit(main())
