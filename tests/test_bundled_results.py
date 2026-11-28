"""Offline checks for the correction and the evidence distributed with this repository."""

import csv
import hashlib
import json
from pathlib import Path
import unittest

import numpy as np

from r103.corrector import correct
from results.summarize import read_results

ROOT = Path(__file__).resolve().parents[1]


class PublishedEvidenceTests(unittest.TestCase):
    def test_r103_includes_all_registered_starts(self):
        panel = json.loads((ROOT / "results/starts.json").read_text())
        registered = {
            f"{region}_seed_{seed}"
            for region, block in panel.items()
            for seed in block["starts"]
        }
        self.assertEqual(len(registered), 28)
        self.assertEqual(set(read_results()), registered)

    def test_fibre_scores_cover_all_registered_starts_and_methods(self):
        panel = json.loads((ROOT / "r094/fibre-panel.json").read_text())
        registered = {
            (block["revision"], block["block"], start["id"])
            for block in panel["blocks"] for start in block["starts"]
        }
        with (ROOT / "r094/paired-scores.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(registered), 48)
        self.assertEqual(len(rows), len(registered))
        self.assertEqual({(r["revision"], r["region"], r["start"]) for r in rows}, registered)
        for row in rows:
            for method in ("VC3D", "R094", "R103"):
                self.assertIn(int(row[method]), range(42), (row["start"], method))

    def test_five_example_meshes_and_scores_match_the_registered_evidence(self):
        panel = json.loads((ROOT / "r094/fibre-panel.json").read_text())
        starts = {s["id"]: s for block in panel["blocks"] for s in block["starts"]}
        with (ROOT / "r094/paired-scores.csv").open(newline="") as stream:
            scores = {row["start"]: row for row in csv.DictReader(stream)}
        cases = json.loads((ROOT / "r094/examples.json").read_text())["cases"]
        self.assertEqual(len({case["id"] for case in cases}), 5)
        for case in cases:
            for method in ("VC3D", "R094", "R103"):
                with self.subTest(case=case["id"], method=method):
                    mesh = np.asarray(case["meshes_zyx"][method], dtype="<f4")
                    digest = hashlib.sha256(mesh.tobytes()).hexdigest()
                    self.assertEqual(digest, starts[case["id"]]["mesh_sha256"][method])
                    self.assertEqual(digest, case["mesh_sha256"][method])
                    self.assertEqual(case["scores"][method], int(scores[case["id"]][method]))

    def test_flat_ct_keeps_an_already_aligned_strip(self):
        volume = np.zeros((128, 128, 128), dtype=np.uint8)
        volume[63:66] = 180
        strip = np.empty((12, 9, 3), dtype="<f4")
        strip[:, :, 0] = 64
        strip[:, :, 1] = np.arange(40, 52)[:, None]
        strip[:, :, 2] = np.arange(55, 64)
        chosen, _, diagnostic = correct(volume, strip.copy(), strip.copy())
        np.testing.assert_array_equal(chosen, strip)
        self.assertEqual(diagnostic["selected"], "R094")
