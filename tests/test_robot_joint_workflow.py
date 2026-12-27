"""机器人关节（NGW）Skill 适配验收：三模式执行、双语绘图、防篡改与独立复算。"""
import json
import os
from pathlib import Path
import re
import tempfile
import unittest

from gear_transmission.robot_joint_workflow import (
    identity, prepare_request, read_json, replay_run, run_case,
)


ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'gear-skills.project.json').is_file())
ASSETS = ROOT / 'skills/robot-joint-design/assets'


class RobotJointWorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=os.environ.get('GEAR_SKILLS_TEST_TMP'))
        self.addCleanup(self.temp.cleanup)
        self.output = Path(self.temp.name)

    def _fast_analyze_case(self):
        payload = read_json(ASSETS / 'dfki_pendulum_case.json')
        payload['duty_segments'] = payload['duty_segments'][:2]
        payload['mesh'].update(phases=4, strips=5)
        return payload

    def test_identity_is_pinned_and_checks_shared_contact_kernel(self):
        info = identity()
        self.assertEqual(info['versions']['kernel'], '0.8.2')
        self.assertEqual(info['shared_contact_version'], '0.5.0')
        self.assertEqual(info['source_commit'], 'e9960787cd9edec7793ff4a56cf28b3a78aae463')

    def test_single_stage_analyze_plots_and_replay(self):
        payload = self._fast_analyze_case()
        mode, _, summary = prepare_request(payload)
        self.assertEqual(mode, 'analyze')
        self.assertEqual(summary['duty_segment_count'], 2)

        run = run_case(payload, self.output / 'joint', plots=True, lang='en')
        self.assertEqual(run['status'], 'completed')
        self.assertEqual(run['mode'], 'analyze')
        self.assertTrue((self.output / 'joint/figures/01_joint_overview.png').is_file())
        self.assertTrue((self.output / 'joint/figures/02_contact_pressure_maps.png').is_file())
        for name in ('01_joint_overview.svg', '02_contact_pressure_maps.svg'):
            svg = (self.output / 'joint/figures' / name).read_text(encoding='utf-8')
            self.assertIsNone(re.search(r'[\u3400-\u9fff]', svg), f'英文图残留中文：{name}')

        replay = replay_run(self.output / 'joint', self.output / 'joint-replay')
        self.assertTrue(replay['passed'])
        self.assertGreater(replay['contact_arrays_checked'], 0)
        self.assertTrue(replay['contact_arrays_passed'])

    def test_two_stage_and_tamper_rejection(self):
        payload = read_json(ASSETS / 'two_stage_ngw.json')
        run = run_case(payload, self.output / 'two-stage')
        self.assertEqual(run['status'], 'completed')
        self.assertEqual(run['mode'], 'two-stage')
        self.assertAlmostEqual(run['summary']['ratio'], 20.0)
        self.assertTrue(replay_run(self.output / 'two-stage', self.output / 'two-stage-replay')['passed'])

        target = self.output / 'two-stage/calculation/two_stage.json'
        data = json.loads(target.read_text(encoding='utf-8'))
        data['ratio'] = 999.0
        target.write_text(json.dumps(data), encoding='utf-8')
        with self.assertRaisesRegex(ValueError, 'SHA256'):
            replay_run(self.output / 'two-stage', self.output / 'two-stage-tampered')

    def test_requirements_design_small_search_and_replay(self):
        payload = read_json(ASSETS / 'mn8014_design_requirements.json')
        payload['search'].update(
            sun_teeth_range=[25, 25],
            planet_teeth_range=[65, 65],
            modules_m=[0.0005],
            face_widths_m=[0.016, 0.02],
            planet_counts=[3],
        )
        payload['analysis']['mesh'].update(phases=4, strips=5)
        payload['maximum_evaluations'] = 4
        run = run_case(payload, self.output / 'design', plots=True, lang='en')
        self.assertEqual(run['status'], 'completed')
        self.assertEqual(run['mode'], 'design')
        self.assertEqual(run['summary']['status'], 'selected')
        self.assertTrue((self.output / 'design/figures/03_candidates_tradeoff.png').is_file())
        self.assertTrue((self.output / 'design/design/selected_input.json').is_file())
        replay = replay_run(self.output / 'design', self.output / 'design-replay')
        self.assertTrue(replay['passed'])


if __name__ == '__main__':
    unittest.main()
