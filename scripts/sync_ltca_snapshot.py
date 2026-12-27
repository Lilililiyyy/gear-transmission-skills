"""维护工具：同步独立项目的计算、案例、后处理及对标输入，保留原始字节。"""
import argparse
import ast
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def selected_files(source):
    """从已跟踪文件选取运行资源；不把历史结果、缓存和 Git 目录打包。"""
    tracked = subprocess.check_output(['git', '-C', str(source), 'ls-files', '-z']).decode().split('\0')
    return sorted(name for name in tracked if name and (
        name in {'LICENSE', 'pyproject.toml', 'constraints.txt'}
        or name.startswith('gear_contact/') and name.endswith('.py')
        or name.startswith('docs/') and name.endswith('.md')
        or name.startswith('examples/masta_reference/')
        or name.startswith('examples/') and len(Path(name).parts) == 2 and Path(name).suffix in {'.py', '.json'}))


def committed_files(source, commit, files):
    """从固定提交读取原始blob；忽略检出时的换行转换，保留原证据已有CRLF。"""
    return {name: subprocess.check_output(['git', '-C', str(source), 'show', f'{commit}:{name}'])
            for name in files}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True, help='独立 LTCA 项目的干净检出目录')
    parser.add_argument('--check', action='store_true', help='只校验完整资源清单及字节，不写入')
    args = parser.parse_args()
    root = next(p for p in Path(__file__).resolve().parents if (p/'gear-skills.project.json').is_file())
    source = args.source.resolve()
    git = lambda *a: subprocess.check_output(['git', '-C', str(source), *a]).decode().strip()
    if git('status', '--porcelain'):
        raise ValueError('来源项目含未提交修改，请先固定来源版本')
    commit = git('rev-parse', 'HEAD')
    files = selected_files(source)
    contents = committed_files(source, commit, files)
    target = root/'packages/cylindrical-gear-ltca'
    manifest_path = root/'src/gear_transmission/kernel_snapshot.json'
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    hashes = {name: hashlib.sha256(contents[name]).hexdigest() for name in files}
    version = next(ast.literal_eval(node.value) for node in ast.parse(contents['gear_contact/__init__.py'].decode('utf-8')).body
                   if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == '__version__' for t in node.targets))
    mapping_path = root/'docs/source-map.json'
    mapping = json.loads(mapping_path.read_text(encoding='utf-8'))
    example_symbols = {
        'gear_contact/adaptive.py': ['validate_adaptive_settings', 'AdaptiveResult', 'analyze_adaptive', 'analyze_adaptive_config'],
        'gear_contact/convergence.py': ['metrics_from_arrays', 'compare_metrics', 'check_result', 'resolution_sample'],
        'gear_contact/io.py': ['export_adaptive'],
        'gear_contact/design.py': ['DesignStudy', 'compare_designs', 'robust_design_search', 'sweep_parameter', '_selected_pressure_pa'],
        'gear_contact/contact_display.py': ['contact_pass_data', 'draw_contact_pass', 'plot_contact_pass_comparison', 'load_plot_result'],
        'gear_contact/config.py': ['_shaft_from_config'],
        'gear_contact/shaft.py': ['ShaftSegment', 'LinearBearing', 'Shaft', 'ShaftSystem', '_element_stiffness',
                                  'solve_shaft', '_ShaftCoupling'],
        'examples/response_regression.py': ['response_values', 'validate_baseline', 'compare_response', 'run'],
        'examples/check_convergence_matrix.py': ['case_config', 'run', 'exit_code'],
        'examples/run_cylindrical_workflow.py': ['prepare_case', 'calculate_case', 'run'],
        'examples/case_contact_plotting.py': ['repeat_cycle_for_display', '_project_line_samples', 'plot_case_contact'],
        'examples/case_native_contact_plotting.py': ['project_contact_pass_samples', 'plot_native_contact_comparison'],
        'examples/case_geometry_plotting.py': ['plot_case_geometry'],
        'examples/case_sensitivity.py': ['run_case_sensitivity'],
    }
    relocated = {('examples/check_convergence_matrix.py', 'metrics_from_arrays'),
                 ('examples/check_convergence_matrix.py', 'compare_metrics')}
    records = {(r['source_file'], r['symbol']): r for r in mapping['symbols']
               if (r['source_file'], r['symbol']) not in relocated}
    for name, symbols in example_symbols.items():
        for symbol in symbols:
            records.setdefault((name, symbol), {'source_project': 'cylindrical-gear-ltca',
                'source_file': name, 'integrated_file': 'packages/cylindrical-gear-ltca/'+name,
                'symbol': symbol, 'implementation': '原字节保留的公开内核／验证／后处理实现'})
    for (name, symbol), record in records.items():
        node = next(n for n in ast.parse(contents[name].decode('utf-8')).body
                    if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and n.name == symbol)
        record.update(lines=[node.lineno, node.end_lineno], sha256=hashes[name])
    mapping.update(symbols=list(records.values()), source_base_commit=commit, kernel_version=version)
    shaft_example = root/'skills/cylindrical-gear-analysis/assets/shaft_bearing_case.json'
    shaft_request = {'schema': 'gear_ltca_request_v1',
                     'case': json.loads(contents['examples/shaft_bearing_case.json'])}
    example_text = json.dumps(shaft_request, ensure_ascii=False, indent=2)+'\n'
    if args.check:
        assert manifest['source_base_commit'] == commit, '来源提交不一致'
        assert manifest['files'] == hashes, '登记资源不完整或来源哈希变化'
        assert all((target/name).read_bytes() == contents[name] for name in files), '快照与来源提交字节不一致'
        assert json.loads(mapping_path.read_text(encoding='utf-8')) == mapping, '函数来源映射未更新'
        assert shaft_example.read_text(encoding='utf-8') == example_text, '轴系示例未同步'
    else:
        for name in set(manifest['files'])-set(files):
            stale = (target/name).resolve()
            if not stale.is_relative_to(target.resolve()):
                raise ValueError('旧快照文件路径超出集成目录：'+name)
            stale.unlink()
        for name in files:
            (target/name).parent.mkdir(parents=True, exist_ok=True)
            (target/name).write_bytes(contents[name])
        manifest.update(source_base_commit=commit, files=hashes, kernel_version=version,
                        runtime_scope='完整计算模块、案例编排、绘图后处理、案例输入及公开对标资源；不含生成结果和缓存')
        manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
        mapping_path.write_text(json.dumps(mapping, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
        shaft_example.write_text(example_text, encoding='utf-8')
    subprocess.run([sys.executable, str(root/'scripts/release.py'), '--check' if args.check else '--sync'], check=True)
    print(json.dumps({'checked': args.check, 'source_commit': commit, 'files': len(files)}, ensure_ascii=False))


if __name__ == '__main__':
    main()
