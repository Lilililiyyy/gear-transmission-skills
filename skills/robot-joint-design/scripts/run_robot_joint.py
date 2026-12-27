"""新写 Skill 入口：优先使用当前或已登记环境调用 robot-joint-design 内核，不改写公式。"""
import json
import os
from pathlib import Path
import subprocess
import sys


def _discover_python():
    here = Path(__file__).resolve()
    receipt = here.parents[2] / '.gear-transmission-skills-install.json'
    if receipt.is_file():
        try:
            data = json.loads(receipt.read_text(encoding='utf-8'))
            candidate = Path(data.get('python', ''))
            if candidate.is_file():
                return candidate
        except (OSError, ValueError, TypeError):
            pass
    for parent in here.parents:
        if (parent / 'gear-skills.project.json').is_file():
            candidate = parent / ('.venv/Scripts/python.exe' if os.name == 'nt' else '.venv/bin/python')
            if candidate.is_file():
                return candidate
            break
    return None


def _run():
    try:
        from gear_transmission.robot_joint_cli import main
    except ModuleNotFoundError as error:
        if not os.environ.get('_GEAR_SKILLS_REEXEC'):
            python = _discover_python()
            if python is not None and python.resolve() != Path(sys.executable).resolve():
                env = {**os.environ, '_GEAR_SKILLS_REEXEC': '1', 'PYTHONUTF8': '1'}
                return subprocess.call([str(python), '-B', str(Path(__file__).resolve()), *sys.argv[1:]], env=env)
        print(
            '缺少运行依赖：未在当前 Python 环境找到 gear_transmission。缺失模块：' + str(error) + '\n'
            '请任选以下方式之一：\n'
            '  1) 已克隆完整仓库：运行 scripts/update-codex-skills.ps1（或 .sh），或使用仓库 .venv 解释器；\n'
            '  2) 独立安装 Python 包：pip install "gear-transmission-skills[plots]"，或使用 uvx --from "gear-transmission-skills[plots]" gear-robot-joint ...。\n'
            'Missing runtime dependency `gear_transmission`. Install with `pip install "gear-transmission-skills[plots]"` '
            'or run with the repository .venv Python (see references/runtime.md).',
            file=sys.stderr,
        )
        return 1
    return main()


if __name__ == '__main__':
    raise SystemExit(_run())
