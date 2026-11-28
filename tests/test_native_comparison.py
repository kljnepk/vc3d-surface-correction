"""Check the published fixed-setting results and the geometry distributed with them."""
from pathlib import Path
import hashlib
import importlib.util
import unittest

import numpy as np


COMPARISON = Path(__file__).resolve().parents[1] / 'native-comparison'
spec = importlib.util.spec_from_file_location('native_comparison_evidence', COMPARISON / 'verify.py')
evidence = importlib.util.module_from_spec(spec)
spec.loader.exec_module(evidence)


class NativeComparisonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        evidence.verify_files()
        cls.starts, cls.cases, cls.replays = evidence.records()

    def test_fixed_settings_and_replay_count(self):
        # Integer sums retain full precision for all 48 starts.
        expected = {
            'PROJECTION': (695, 991, 974),
            'MIDPOINT': (713, 1024, 971),
            'HEUN': (713, 1024, 971),
            'RK4': (709, 1004, 971),
        }
        for mode, totals in expected.items():
            methods = (f'E_{mode}_SEGMENTED', f'H_{mode}_R094', f'H_{mode}_R103')
            actual = tuple(sum(arms[m]['longest_run'] for arms in self.cases.values()) for m in methods)
            self.assertEqual(actual, totals, mode)
        self.assertEqual(len(self.replays), 192)

    def test_thresholds_and_exclusive_cases(self):
        self.assertEqual(evidence.family_counts(self.cases, 'longest_run'), (9, 3, 3, 33))
        self.assertEqual(evidence.family_counts(self.cases, 'prefix_run'), (8, 2, 3, 35))

        def passing(methods):
            return {case for case, arms in self.cases.items()
                    if any(arms[m]['longest_run'] >= 30 for m in methods)}

        native = passing(evidence.NATIVE)
        uniform = passing([f'H_{mode}_R094' for mode in evidence.MODES])
        final = passing(evidence.CORRECTED)
        self.assertEqual(len(final - native - uniform), 3)
        self.assertEqual(len(uniform - native - final), 3)

    def test_each_score_points_to_the_registered_geometry(self):
        with np.load(COMPARISON / 'meshes.npz', allow_pickle=False) as bundle:
            used = {r['mesh_sha256'] for arms in self.cases.values() for r in arms.values()}
            self.assertEqual(set(bundle.files), used)
            for case, arms in self.cases.items():
                seed = np.asarray(self.starts[case][1]['seed_zyx'], dtype='<f4')
                for method, row in arms.items():
                    with self.subTest(case=case, method=method):
                        digest = row['mesh_sha256']
                        mesh = bundle[digest]
                        self.assertEqual(mesh.shape, (row['rows'], 9, 3))
                        self.assertEqual(mesh.dtype, np.dtype('<f4'))
                        self.assertEqual(hashlib.sha256(mesh.tobytes()).hexdigest(), digest)
                        np.testing.assert_array_equal(mesh[:3], seed)


if __name__ == '__main__':
    unittest.main()
