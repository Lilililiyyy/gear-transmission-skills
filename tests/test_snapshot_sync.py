"""来源提交字节验收：检出换行转换不应进入快照，历史CRLF证据不得规范化。"""
import importlib.util
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from scripts import sync_bevel_snapshot as bevel
from scripts import sync_robot_joint_snapshot as rjd


ROOT = next(p for p in Path(__file__).resolve().parents if (p/'gear-skills.project.json').is_file())
SPEC = importlib.util.spec_from_file_location('sync_ltca_snapshot', ROOT/'scripts/sync_ltca_snapshot.py')
SYNC = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SYNC)


class SnapshotSyncTests(unittest.TestCase):
    def test_bevel_check_verifies_commit_bytes_examples_and_stale_files(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('GEAR_SKILLS_TEST_TMP')) as directory:
            root = Path(directory)
            source = root / 'upstream'
            (source / 'bevel_gear').mkdir(parents=True)
            (source / 'examples').mkdir()
            (source / '.gitattributes').write_bytes(b'*.py text eol=lf\n*.json -text\n')
            module = source / 'bevel_gear/__init__.py'
            module.write_bytes(b"__version__ = '0.10.0'\n")
            for name in bevel.EXAMPLES:
                (source / 'examples' / name).write_bytes(b'{}\r\n')
            git = ['git', '-C', str(source)]
            subprocess.run(git + ['init', '-q'], check=True)
            subprocess.run(git + ['add', '.'], check=True)
            subprocess.run(git + ['-c', 'user.name=Test', '-c', 'user.email=test@example.invalid',
                                  'commit', '-qm', '固定初始版本'], check=True)
            module.write_bytes(b"__version__ = '0.10.0'\r\n")
            subprocess.run(git + ['add', 'bevel_gear'], check=True)
            (root / 'src/gear_transmission').mkdir(parents=True)
            (root / 'src/gear_transmission/bevel_snapshot.json').write_bytes(b'{"files":{}}')
            (root / 'scripts').mkdir()
            (root / 'scripts/release.py').touch()
            # 以同一目录的另一种写法模拟短路径，确保各平台都覆盖路径规范化。
            with patch.object(bevel, 'root_path', return_value=source / '..'):
                bevel.sync(source)
                bevel.sync(source, check=True)
                target = root / 'packages/bevel-gear-design/bevel_gear'
                self.assertEqual((target / '__init__.py').read_bytes(), b"__version__ = '0.10.0'\n")
                asset = root / 'skills/bevel-gear-design/assets' / bevel.EXAMPLES[0]
                self.assertEqual(asset.read_bytes(), b'{}\r\n')
                asset.write_bytes(b'{}\n')
                with self.assertRaisesRegex(ValueError, '未同步'):
                    bevel.sync(source, check=True)
                self.assertEqual(asset.read_bytes(), b'{}\n')
                (target / 'extra.py').touch()
                with self.assertRaisesRegex(ValueError, '未登记'):
                    bevel.sync(source, check=True)

    def test_committed_bytes_ignore_checkout_conversion_and_preserve_raw_evidence(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('GEAR_SKILLS_TEST_TMP')) as directory:
            repo = Path(directory)
            def git(*args):
                return subprocess.check_output(['git', '-C', str(repo), *args], stderr=subprocess.DEVNULL)
            git('init')
            git('config', 'core.autocrlf', 'false')
            (repo/'.gitattributes').write_bytes(b'*.py text eol=lf\n*.json -text\n')
            (repo/'kernel.py').write_bytes(b'value = 1\n')
            original_evidence = b'{"index": [0, 1]}\r\n'
            (repo/'evidence.json').write_bytes(original_evidence)
            git('add', '.')
            git('-c', 'user.name=Snapshot Test', '-c', 'user.email=snapshot@example.invalid',
                'commit', '-m', '固定字节夹具')
            commit = git('rev-parse', 'HEAD').decode().strip()
            (repo/'kernel.py').write_bytes(b'value = 1\r\n')
            # 旧版Git需刷新索引才能确认仅换行转换；入库内容仍为原LF字节。
            git('add', 'kernel.py')
            self.assertEqual(git('status', '--porcelain'), b'')
            result = SYNC.committed_files(repo, commit, ['kernel.py', 'evidence.json'])
            self.assertEqual(result['kernel.py'], b'value = 1\n')
            self.assertEqual(result['evidence.json'], original_evidence)

    def test_robot_joint_check_verifies_commit_bytes_and_examples(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('GEAR_SKILLS_TEST_TMP')) as directory:
            root = Path(directory)
            source = root / 'upstream'
            (source / 'robot_joint').mkdir(parents=True)
            (source / 'examples').mkdir()
            (source / '.gitattributes').write_bytes(b'*.py text eol=lf\n*.json -text\n')
            module = source / 'robot_joint/__init__.py'
            module.write_bytes(b"__version__ = '0.8.2'\n")
            for name in rjd.EXAMPLES:
                (source / 'examples' / name).write_bytes(b'{}\r\n')
            git = ['git', '-C', str(source)]
            subprocess.run(git + ['init', '-q'], check=True)
            subprocess.run(git + ['add', '.'], check=True)
            subprocess.run(git + ['-c', 'user.name=Test', '-c', 'user.email=test@example.invalid',
                                  'commit', '-qm', '固定机器人关节初始版本'], check=True)
            (root / 'src/gear_transmission').mkdir(parents=True)
            (root / 'scripts').mkdir()
            (root / 'scripts/release.py').touch()
            with patch.object(rjd, 'root_path', return_value=source / '..'):
                rjd.sync(source)
                rjd.sync(source, check=True)
                target = root / 'packages/robot-joint-design/robot_joint'
                self.assertEqual((target / '__init__.py').read_bytes(), b"__version__ = '0.8.2'\n")
                asset = root / 'skills/robot-joint-design/assets' / rjd.EXAMPLES[0]
                self.assertEqual(asset.read_bytes(), b'{}\r\n')


if __name__ == '__main__':
    unittest.main()
