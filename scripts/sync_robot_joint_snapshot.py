"""新写快照工具：从干净的公开机器人关节工程复制原字节并登记文件及函数来源。"""
import argparse
import ast
import hashlib
from io import BytesIO
import json
from pathlib import Path
import subprocess
import sys


def root_path():
    return next(p for p in Path(__file__).resolve().parents if (p / 'gear-skills.project.json').is_file())


EXAMPLES = ('dfki_pendulum_case.json', 'mn8014_design_requirements.json', 'two_stage_ngw.json')


def selected(name):
    path = Path(name)
    return (name.startswith('robot_joint/') and path.suffix == '.py'
            or name.startswith('docs/') and path.suffix == '.md'
            or name in ('LICENSE', 'pyproject.toml'))


def committed_files(source, commit):
    """批量读取固定提交的原始对象，避免检出时换行转换或混入未跟踪文件。"""
    git = ['git', '-C', str(source)]
    paths = subprocess.check_output(git + ['ls-tree', '-rz', '--name-only', commit]).decode().split('\0')
    names = sorted(name for name in paths if selected(name))
    names.extend('examples/' + name for name in EXAMPLES)
    request = ''.join(f'{commit}:{name}\n' for name in names).encode()
    data = BytesIO(subprocess.check_output(git + ['cat-file', '--batch'], input=request))
    contents = {}
    for name in names:
        header = data.readline().split()
        if len(header) != 3 or header[1] != b'blob':
            raise ValueError('固定提交缺少文件：' + name)
        contents[name] = data.read(int(header[2]))
        if data.read(1) != b'\n':
            raise ValueError('来源对象长度异常：' + name)
    return contents


def sync(source, *, check=False):
    root = root_path().resolve()
    source = Path(source).resolve()

    def git(*args):
        return subprocess.check_output(['git', '-C', str(source), *args], text=True, encoding='utf-8').strip()

    if git('status', '--porcelain'):
        raise ValueError('来源工程含未提交修改，不能登记为干净提交快照')
    commit = git('rev-parse', 'HEAD')
    contents = committed_files(source, commit)
    version = next(ast.literal_eval(node.value) for node in ast.parse(contents['robot_joint/__init__.py']).body
                   if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == '__version__' for t in node.targets))
    destination = root / 'packages/robot-joint-design'
    assets = root / 'skills/robot-joint-design/assets'
    outputs = {assets / name: contents.pop('examples/' + name) for name in EXAMPLES}
    files, functions = {}, []
    for relative, data in contents.items():
        outputs[destination / relative] = data
        files[relative] = hashlib.sha256(data).hexdigest()
        if relative.endswith('.py'):
            tree = ast.parse(data.decode('utf-8-sig'))
            for node in ast.walk(tree):
                if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    functions.append(dict(source_file=relative, source_sha256=files[relative],
                        source_function=node.name, start_line=node.lineno, end_line=node.end_lineno,
                        snapshot_file='packages/robot-joint-design/' + relative,
                        implementation='原字节保留的公开重建计算内核；未在适配层改写公式'))
    identity = dict(schema=1, source_repository='https://github.com/Lilililiyyy/robot-joint-design',
        source_commit=commit, source_clean=True, source_version=version,
        snapshot_path='packages/robot-joint-design',
        shared_contact_kernel='packages/cylindrical-gear-ltca/gear_contact',
        files=files,
        implementation='公开机器人关节计算内核快照（共用本库已登记的 gear_contact 快照）；Skill工作流为新写适配')
    manifest = root / 'src/gear_transmission/robot_joint_snapshot.json'
    previous = json.loads(manifest.read_text(encoding='utf-8'))['files'] if manifest.is_file() else {}
    existing = ({p.relative_to(destination).as_posix() for p in destination.rglob('*') if p.is_file()}
                if destination.is_dir() else set())
    stale = {name for name in existing - files.keys() if selected(name)}
    for name in stale:
        path = destination / name
        if (check or not path.resolve().is_relative_to(destination.resolve())
                or hashlib.sha256(path.read_bytes()).hexdigest() != previous.get(name)):
            raise ValueError('快照包含过期或未登记文件：' + name)
    for path, value in ((manifest, identity), (root / 'docs/robot-joint-source-map.json', dict(**identity, functions=functions))):
        outputs[path] = (json.dumps(value, ensure_ascii=False, indent=2) + '\n').encode()
    for path, data in outputs.items():
        if not path.resolve().is_relative_to(root):
            raise ValueError('目标路径越界：' + str(path))
        if path.is_file() and path.read_bytes() == data:
            continue
        if check:
            raise ValueError('资源或来源记录未同步：' + str(path))
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    for name in stale:
        (destination / name).unlink()
    subprocess.run([sys.executable, str(root / 'scripts/release.py'), '--check' if check else '--sync'], check=True)
    print(json.dumps(dict(checked=check, commit=commit, files=len(files), functions=len(functions)), ensure_ascii=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='同步公开机器人关节计算内核快照')
    parser.add_argument('--source', required=True)
    parser.add_argument('--check', action='store_true', help='只读核验快照、来源映射及案例')
    args = parser.parse_args()
    sync(args.source, check=args.check)
