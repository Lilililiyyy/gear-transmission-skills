"""圆柱齿轮 0.5.0 自适应离散、局部边界二分、英文绘图与便携入口验收测试。"""
import os
from pathlib import Path
import re
import tempfile
import unittest

from gear_transmission.protocol import prepare_request, read_json
from gear_transmission.replot import replot_run
from gear_transmission.workflow import replay_run, run_adaptive_request, run_request


ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'gear-skills.project.json').is_file())
ASSETS = ROOT / 'skills/cylindrical-gear-analysis/assets'


class AdaptiveAndEnglishPlottingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=os.environ.get('GEAR_SKILLS_TEST_TMP'))
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)

    def _small_request(self):
        request = read_json(ASSETS / 'single_case.json')
        request['case'].update(phases=4, strips=5)
        return request

    def test_refine_boundaries_protocol_and_iso_rejection(self):
        request = self._small_request()
        request['case']['refine_boundaries'] = True
        prepared = prepare_request(request)
        self.assertTrue(prepared['kwargs']['refine_boundaries'])
        run = run_request(request, self.directory / 'refined')
        self.assertEqual(run['status'], 'completed')
        self.assertTrue(replay_run(self.directory / 'refined', self.directory / 'refined-replay')['passed'])

        request['case'].update(elastic_mode='iso', local_contact=False,
                               iso_settings={'nominal_pinion_torque_n_m': 80})
        with self.assertRaisesRegex(ValueError, 'refine_boundaries'):
            prepare_request(request)

    def test_adaptive_workflow_plots_and_deterministic_replay(self):
        request = self._small_request()
        settings = {'space_levels': [5, 9, 17], 'phase_levels': [4, 8, 16], 'relative_tolerance': 0.2}
        run = run_adaptive_request(request, self.directory / 'adaptive',
                                   adaptive_settings=settings, plots=True, lang='en')
        self.assertEqual(run['status'], 'completed')
        self.assertEqual(run['workflow_kind'], 'cylindrical_adaptive_v1')
        self.assertTrue((self.directory / 'adaptive/adaptive/study.json').is_file())
        self.assertTrue((self.directory / 'adaptive/plots/08_adaptive_convergence.png').is_file())
        svg = (self.directory / 'adaptive/plots/08_adaptive_convergence.svg').read_text(encoding='utf-8')
        self.assertIsNone(re.search(r'[\u3400-\u9fff]', svg), '英文自适应收敛图不应残留中文字符')

        replay = replay_run(self.directory / 'adaptive', self.directory / 'adaptive-replay')
        self.assertTrue(replay['passed'])
        self.assertTrue(replay['adaptive_study_equal'])

        replot = replot_run(self.directory / 'adaptive', self.directory / 'adaptive-replot-en', lang='en')
        self.assertEqual(replot['status'], 'completed')
        self.assertFalse(replot['solver_executed'])
        self.assertTrue((self.directory / 'adaptive-replot-en/plots/08_adaptive_convergence.png').is_file())

    def test_adaptive_rejects_study_combination(self):
        request = read_json(ASSETS / 'crown_study.json')
        request['adaptive'] = {'space_levels': [5, 9, 17], 'phase_levels': [4, 8, 16]}
        with self.assertRaisesRegex(ValueError, 'study'):
            prepare_request(request)

    def test_english_plots_have_no_cjk_text(self):
        request = read_json(ASSETS / 'crown_study.json')
        request['case'].update(phases=4, strips=5)
        request['study']['designs'] = request['study']['designs'][:2]
        request['study']['operating_points'] = request['study']['operating_points'][:1]
        run = run_request(request, self.directory / 'study-en', plots=True, lang='en')
        self.assertEqual(run['status'], 'completed')
        svgs = list((self.directory / 'study-en/plots').rglob('*.svg'))
        self.assertGreaterEqual(len(svgs), 3)
        for path in svgs:
            text = path.read_text(encoding='utf-8')
            self.assertIsNone(re.search(r'[\u3400-\u9fff]', text), f'英文 SVG 残留中文：{path}')

    def test_full_case_english_plots_succeed(self):
        from gear_transmission.upstream import snapshot_root
        request = read_json(snapshot_root() / 'examples/helical_18_77_case.json')
        request['analysis'].update(phases=4, strips=5)
        run = run_request(request, self.directory / 'case-base')
        self.assertEqual(run['status'], 'completed')
        replay = replay_run(self.directory / 'case-base', self.directory / 'case-en', plots=True, lang='en')
        self.assertTrue(replay['passed'])
        for name in ('03_ltca_cycle.svg', '04_contact_pattern.svg', '07_project_contact_pass.svg'):
            svg = (self.directory / 'case-en/plots' / name).read_text(encoding='utf-8')
            self.assertIsNone(re.search(r'[\u3400-\u9fff]', svg), f'英文案例复算图残留中文：{name}')


if __name__ == '__main__':
    unittest.main()
