"""工作流回归：单一轴向定位支承的位移、反力和接触分配。"""
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np

from gear_transmission.protocol import read_json
from gear_transmission.workflow import replay_run, run_request

ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'gear-skills.project.json').is_file())


class ShaftOutputTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(dir=os.environ.get('GEAR_SKILLS_TEST_TMP'))
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)
        self.request = read_json(ROOT / 'skills/cylindrical-gear-analysis/assets/shaft_bearing_case.json')

    def test_locating_bearing_stiffness(self):
        # 此案例仅有一个轴向定位点。刚度加倍应使其轴向沉降减半，轴向合力不变。
        first, second = self.directory / 'original', self.directory / 'stiffer'
        run_request(self.request, first)
        bearing = self.request['case']['shaft_system']['pinion']['bearings'][0]
        self.assertEqual(bearing.pop('stiffness_n_per_m'), [200e6, 200e6, 120e6])
        bearing['stiffness_n_per_mm'] = [200000, 200000, 240000]
        run_request(self.request, second)
        self.assertTrue(replay_run(second, self.directory / 'replay')['passed'])
        base, changed = (folder / 'cases/case_001' for folder in (first, second))
        with np.load(base / 'arrays.npz') as a, np.load(changed / 'arrays.npz') as b:
            np.testing.assert_array_equal(a['active_mask'], b['active_mask'])
            np.testing.assert_allclose(a['forces_n'], b['forces_n'], rtol=1e-7, atol=1e-6)
        before = read_json(base / 'diagnostics.json')['elasticity']
        after = read_json(changed / 'diagnostics.json')['elasticity']
        self.assertEqual(len(before), self.request['case']['phases'])
        for old, new in zip(before, after, strict=True):
            a, b = (phase['shaft_bearing']['pinion'] for phase in (old, new))
            self.assertGreater(abs(a['translation_m'][0][2]), 1e-10)
            self.assertAlmostEqual(a['translation_m'][0][2] / 2, b['translation_m'][0][2], delta=1e-10)
            np.testing.assert_allclose(a['bearing_reactions_n'], b['bearing_reactions_n'], atol=1e-6)
