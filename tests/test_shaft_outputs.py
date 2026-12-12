"""工作流回归：单一轴向定位支承的位移、反力和接触分配。"""
import csv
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

    def test_shaft_csv_uses_node_indices_and_preserves_reactions(self):
        self.request['case']['shaft_system']['wheel']['bearings'].reverse()
        output = self.directory / 'shaft'
        run = run_request(self.request, output)
        folder = output / 'cases/case_001'
        self.assertIn('cases/case_001/shaft_nodes.csv', run['artifacts'])
        with (folder / 'shaft_nodes.csv').open(encoding='utf-8-sig', newline='') as stream:
            rows = list(csv.DictReader(stream))
        diagnostics = read_json(folder / 'diagnostics.json')['elasticity']
        self.assertEqual(len(rows), len(diagnostics) * 6)
        for row in rows:
            i, node = int(row['phase_index']), int(row['node'])
            shaft = diagnostics[i]['shaft_bearing'][row['member']]
            self.assertEqual(float(row['position_m']), shaft['node_positions_m'][node])
            for prefix, unit, name in [('u', 'm', 'translation_m'), ('r', 'rad', 'rotation_rad')]:
                self.assertEqual([float(row[f'{prefix}{a}_{unit}']) for a in 'xyz'], shaft[name][node])
            force = [row[f'f{a}_n'] for a in 'xyz']
            if node in shaft['bearing_nodes']:
                j = shaft['bearing_nodes'].index(node)
                self.assertEqual(list(map(float, force)), shaft['bearing_reactions_n'][j])
            else:
                self.assertEqual(force, ['', '', ''])
        del self.request['case']['shaft_system']
        plain = run_request(self.request, self.directory / 'plain')
        self.assertNotIn('cases/case_001/shaft_nodes.csv', plain['artifacts'])

    def test_report_identifies_peak_node_and_phase(self):
        output = self.directory / 'peaks'
        run_request(self.request, output)
        peaks = read_json(output / 'run.json')['cases'][0]['shaft_extrema']
        report = (output / 'report.md').read_text(encoding='utf-8')
        with (output / 'cases/case_001/shaft_nodes.csv').open(encoding='utf-8-sig', newline='') as stream:
            rows = list(csv.DictReader(stream))
        for member in ('pinion', 'wheel'):
            for key, prefix, unit, scale in [('translation_m', 'u', 'm', 1e6), ('rotation_rad', 'r', 'rad', 1e3),
                                            ('bearing_reaction_n', 'f', 'n', 1)]:
                peak = peaks[member][key]
                values = {(int(r['phase_index']), int(r['node']), float(r['phase'])):
                          np.linalg.norm([float(r[f'{prefix}{a}_{unit}']) for a in 'xyz'])
                          for r in rows if r['member'] == member and r[f'{prefix}x_{unit}']}
                self.assertAlmostEqual(peak['value'], max(values.values()), places=10)
                self.assertAlmostEqual(peak['value'], values[peak['phase_index'], peak['node'], peak['phase']], places=10)
                self.assertIn(f"|{peak['value']*scale:.8g}|{peak['node']}|{peak['phase_index']}|{peak['phase']:.8g}|", report)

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
