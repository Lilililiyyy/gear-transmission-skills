"""新写行为验收：真实直／弧齿强度、来源绑定、错误输入及独立复算。"""
import json
from pathlib import Path
import tempfile
import unittest

from bevel_gear.workflow import load_bevel_case
from gear_transmission.bevel_workflow import identity, prepare_case, read_json, run_case, replay_run


ROOT = next(p for p in Path(__file__).resolve().parents if (p/'gear-skills.project.json').is_file())
ASSETS = ROOT/'skills/bevel-gear-design/assets'


class BevelWorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.output = Path(self.temp.name)

    def test_straight_actual_strength_and_replay(self):
        case = load_bevel_case(ASSETS/'straight_16_32_case.json')
        result = run_case(case, self.output/'run')
        self.assertEqual(result['status'], 'completed')
        data = read_json(self.output/'run/calculation/workflow.json')
        self.assertEqual(data['geometry']['inputs']['wheel_teeth'], 32)
        self.assertIsNotNone(data['strength_assessment'])
        self.assertTrue(replay_run(self.output/'run', self.output/'replay')['passed'])

    def test_spiral_actual_strength_matches_bound_reference(self):
        case = load_bevel_case(ASSETS/'spiral_17_47_case.json')
        reference = read_json(ASSETS/'spiral_17_47_reference.json')
        run = run_case(case, self.output/'run', reference=reference)
        self.assertTrue(run['reference_comparison'])
        result = read_json(self.output/'run/calculation/workflow.json')
        self.assertTrue(result['masta_benchmark']['same_case_inputs'])
        self.assertTrue(result['masta_benchmark']['comparison_passed'])
        self.assertTrue(replay_run(self.output/'run', self.output/'replay')['passed'])

    def test_unrated_and_over_limit_are_distinct_from_failed_execution(self):
        case = load_bevel_case(ASSETS/'straight_16_32_case.json')
        geometry = run_case(case, self.output/'geometry', through='geometry')
        self.assertIsNone(geometry['design_meets_stress_targets'])
        self.assertEqual(geometry['completed_stages'], ['geometry'])
        case['stress_limits']['contact_stress_limit_pa'] = 1e6
        run = run_case(case, self.output/'over-limit')
        self.assertTrue(run['analysis_completed'])
        self.assertFalse(run['design_meets_stress_targets'])
        self.assertIsNone(run['reference_comparison'])
        self.assertIn('设计应力目标未达到', (self.output/'over-limit/report.md').read_text(encoding='utf-8'))

    def test_hypoid_and_inconsistent_manufacturing_rejected(self):
        case = load_bevel_case(ASSETS/'spiral_17_47_case.json')
        case['geometry']['offset_m'] = .001
        with self.assertRaisesRegex(ValueError, '零偏置'):
            prepare_case(case, 'geometry')
        case = load_bevel_case(ASSETS/'spiral_17_47_case.json')
        case['geometry']['wheel_outer_pitch_diameter_m'] *= 1.1
        with self.assertRaises(ValueError):
            prepare_case(case, 'strength')

    def test_existing_output_and_modified_source_data_rejected(self):
        case = load_bevel_case(ASSETS/'straight_16_32_case.json')
        run_case(case, self.output/'run')
        with self.assertRaises(FileExistsError):
            run_case(case, self.output/'run')
        path = self.output/'run/calculation/workflow.json'
        value = json.loads(path.read_text(encoding='utf-8'))
        value['forces'] = {}
        path.write_text(json.dumps(value), encoding='utf-8')
        with self.assertRaisesRegex(ValueError, 'SHA256'):
            replay_run(self.output/'run', self.output/'replay')

    def test_replay_protects_original_and_rejects_added_reference(self):
        case = load_bevel_case(ASSETS/'straight_16_32_case.json')
        original = self.output/'run'
        run_case(case, original)
        with self.assertRaisesRegex(ValueError, '互相包含'):
            replay_run(original, original/'nested')
        self.assertFalse((original/'nested').exists())
        extra = original/'reference.json'
        extra.write_text('{}', encoding='utf-8')
        with self.assertRaisesRegex(ValueError, '未登记'):
            replay_run(original, self.output/'replay')
        self.assertFalse((self.output/'replay').exists())
        extra.unlink()
        self.assertTrue(replay_run(original, self.output/'replay')['passed'])

    def test_diagnostics_require_loaded_contact_before_creating_output(self):
        case = load_bevel_case(ASSETS/'straight_16_32_case.json')
        with self.assertRaisesRegex(ValueError, 'ltca'):
            run_case(case, self.output/'strength', contact_diagnostics=True)
        self.assertFalse((self.output/'strength').exists())

    def test_straight_plot_reads_actual_unloaded_error_without_changing_result(self):
        from gear_transmission.bevel_workflow import _plot_inputs
        from bevel_gear.workflow_plotting import _result_scalar
        phase = {'analytic_unloaded_te_rad': -2e-13}
        source = {'kind': 'straight', 'completed_stages': ['ltca'], 'ltca': {'results': [phase, {}]}}
        mapped, missing = _plot_inputs(source)['ltca']['results']
        self.assertEqual(_result_scalar(mapped, 'actual_unloaded_te_rad', 'unloaded_tca_te_rad'), -2e-13)
        self.assertNotIn('unloaded_tca_te_rad', phase)
        with self.assertRaises(ValueError):
            _result_scalar(missing, 'actual_unloaded_te_rad', 'unloaded_tca_te_rad')

    def test_identity_is_pinned(self):
        self.assertEqual(identity()['source_commit'], 'e476547d97d4f225994a9caf2bf8e443004407c8')


if __name__ == '__main__':
    unittest.main()
