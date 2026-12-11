# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""CLI regression checks for the diagnostic FEM field comparison tool."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np


TOOL = Path(__file__).resolve().parents[3] / "tools/benchmark_fem_reaction_compare.py"


class FieldComparisonTest(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.reference = Path(self.directory.name) / "reference.h5"
        self.candidate = Path(self.directory.name) / "candidate.h5"
        for path in (self.reference, self.candidate):
            with h5py.File(path, "w") as output:
                output["metadata/config/space_charge_coupling_sha256"] = "fixture"
                output["trajectory/positions"] = np.zeros((1, 2, 3))
                output["trajectory/time"] = [0.0]
                output["benchmark_field_samples/stage_0"] = np.ones((2, 3))

    def compare(self, *arguments):
        return subprocess.run(
            [sys.executable, str(TOOL), str(self.reference), str(self.candidate), *arguments],
            capture_output=True, text=True, check=False,
        )

    def test_identical_fields(self):
        result = self.compare()
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertTrue(report["passed"])
        self.assertTrue(report["stages"][0]["bitwise_equal"])

    def test_changed_field_rejected(self):
        with h5py.File(self.candidate, "r+") as output:
            output["benchmark_field_samples/stage_0"][0, 0] = 2.0
        self.assertNotEqual(self.compare().returncode, 0)

    def test_nonfinite_field_rejected(self):
        with h5py.File(self.candidate, "r+") as output:
            output["benchmark_field_samples/stage_0"][0, 0] = np.nan
        self.assertNotEqual(self.compare().returncode, 0)

    def test_different_fixture_rejected(self):
        with h5py.File(self.candidate, "r+") as output:
            output["trajectory/positions"][0, 0, 0] = 0.1
        self.assertNotEqual(self.compare().returncode, 0)

    def test_different_contract_rejected(self):
        with h5py.File(self.candidate, "r+") as output:
            output["metadata/config/space_charge_coupling_sha256"][()] = "other"
        self.assertNotEqual(self.compare().returncode, 0)

    def test_empty_stages_rejected(self):
        for path in (self.reference, self.candidate):
            with h5py.File(path, "r+") as output:
                del output["benchmark_field_samples/stage_0"]
        self.assertNotEqual(self.compare().returncode, 0)

    def test_invalid_tolerance_rejected(self):
        for value in ("-1", "nan", "inf"):
            with self.subTest(value=value):
                self.assertNotEqual(self.compare("--rtol", value).returncode, 0)


if __name__ == "__main__":
    unittest.main()
