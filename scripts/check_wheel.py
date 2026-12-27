"""新写安装验收。在仓库外从 wheel 加载适配层和两个内核，执行案例及复算。"""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    root = Path(__file__).resolve().parents[1]
    assets = root / 'skills'
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory).resolve()
        site = work / 'site'
        env = {**os.environ, 'PYTHONPATH': str(site), 'PIP_DISABLE_PIP_VERSION_CHECK': '1'}

        def run(*args):
            subprocess.run([sys.executable, '-B', *args], cwd=work, env=env, check=True)

        run('-m', 'pip', 'wheel', '--no-deps', '--no-build-isolation', str(root))
        wheel, = work.glob('gear_transmission_skills-*.whl')
        run('-m', 'pip', 'install', '--no-deps', '--target', str(site), str(wheel))
        # 运行环境可能已有可编辑安装。必须确认实际模块都来自刚解包的目录。
        run('-c', """
from importlib import import_module
from pathlib import Path
for name in ('gear_transmission', 'gear_contact', 'gear_ltca_snapshot', 'bevel_gear', 'robot_joint'):
    source = Path(import_module(name).__file__).resolve()
    if not source.is_relative_to(Path('site').resolve()):
        raise RuntimeError(f'{name} 未从本次安装包加载：{source}')
""")
        run(str(root / 'scripts/release.py'), '--check', '--check-installed')
        for module, case, target in [
            ('gear_transmission', 'cylindrical-gear-analysis/assets/shaft_bearing_case.json', 'shaft'),
            ('gear_transmission.bevel_cli', 'bevel-gear-design/assets/straight_16_32_case.json', 'straight'),
            ('gear_transmission.robot_joint_cli', 'robot-joint-design/assets/two_stage_ngw.json', 'two_stage'),
        ]:
            run('-m', module, 'run', str(assets / case), '--output', target)
            run('-m', module, 'replay', target, '--output', target + '-replay')


if __name__ == '__main__':
    main()
