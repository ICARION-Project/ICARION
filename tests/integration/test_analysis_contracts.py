#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Known species/lifecycle fixtures for analysis and installed-resource contracts."""
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

root = Path(sys.argv.pop(1)).resolve()
sys.path.insert(0, str(root))
from analysis.trajectory import (read_species_history, load_species_history,
                                 active_ion_mask, particle_is_active, recorded_death_mask,
                                 DomainBounds)
from analysis.run_report import build_report
from analysis.elimination_histograms import classify_ions
from analysis.mean_positions import compute_stats


class SpeciesContracts(unittest.TestCase):
    def file(self):
        return h5py.File("analysis_contract", "w", driver="core", backing_store=False)

    def strings(self, f, path, values):
        f.create_dataset(path, data=np.asarray(values, dtype=h5py.string_dtype("utf-8")))

    def test_numeric_history_and_frame_selection(self):
        with self.file() as f:
            f["trajectory/species_id_indices"] = np.array([[0, 0], [1, 0]], dtype=np.uint32)
            self.strings(f, "trajectory/species_pool", [["A+"], ["B+"]])
            self.strings(f, "metadata/species/names", ["unrelated+"])
            self.assertEqual(load_species_history(f).tolist(), [["A+", "A+"], ["B+", "A+"]])
            self.assertEqual(read_species_history(f["trajectory"], -1).tolist(), ["B+", "A+"])

    def test_historical_strings_need_no_pool(self):
        with self.file() as f:
            self.strings(f, "trajectory/species_ids", [["A+"], ["B+"]])
            f["trajectory/species_id_indices"] = np.array([[0], [1]])
            self.assertEqual(load_species_history(f).tolist(), [["A+"], ["B+"]])

    def test_representations_must_agree(self):
        with self.file() as f:
            self.strings(f, "trajectory/species_ids", [["A+"]])
            f["trajectory/species_id_indices"] = np.array([[1]])
            self.strings(f, "trajectory/species_pool", ["A+", "B+"])
            with self.assertRaisesRegex(ValueError, "disagree"):
                load_species_history(f)

    def test_malformed_dimensions(self):
        for shape in [(), (1, 1, 1)]:
            with self.subTest(shape=shape), self.file() as f:
                f["trajectory/species_id_indices"] = np.zeros(shape, dtype=np.uint32)
                self.strings(f, "trajectory/species_pool", ["A+"])
                with self.assertRaises(ValueError):
                    load_species_history(f)
        with self.file() as f:
            f["trajectory/species_id_indices"] = np.zeros((2, 1), dtype=np.uint32)
            f["trajectory/time"] = [0.]
            self.strings(f, "trajectory/species_pool", ["A+"])
            with self.assertRaises(ValueError):
                load_species_history(f)

    def test_bad_pool_and_indices(self):
        for pool, indices in [([], [0]), (["A+", "A+"], [0]), ([""], [0]), (["A+"], [-1]), (["A+"], [1]), (["A+"], [0.5])]:
            with self.subTest(pool=pool, indices=indices), self.file() as f:
                self.strings(f, "trajectory/species_pool", pool)
                f["trajectory/species_id_indices"] = np.array(indices)
                with self.assertRaises(ValueError):
                    load_species_history(f)
        with self.file() as f:
            f["trajectory/species_id_indices"] = np.array([0])
            self.strings(f, "metadata/species/names", ["A+"])
            with self.assertRaisesRegex(ValueError, "complete species pool"):
                load_species_history(f)

    def test_invalid_utf8_and_string_index_dimensions(self):
        with self.file() as f:
            f["trajectory/species_id_indices"] = np.array([0])
            f["trajectory/species_pool"] = np.array([b"\xff"])
            with self.assertRaisesRegex(ValueError, "UTF-8"):
                load_species_history(f)
        with self.file() as f:
            self.strings(f, "trajectory/species_ids", [["A+"]])
            f["trajectory/species_id_indices"] = np.array([0])
            self.strings(f, "trajectory/species_pool", ["A+"])
            with self.assertRaisesRegex(ValueError, "incompatible dimensions"):
                load_species_history(f)

    def test_compact_mapping_rejects_clip(self):
        with self.file() as f:
            f["analysis/minimal_transport/species_id_indices"] = np.array([1])
            self.strings(f, "analysis/minimal_transport/species_pool", ["A+"])
            with self.assertRaises(ValueError):
                load_species_history(f)


class LifecycleContracts(unittest.TestCase):
    def test_exact_boundaries(self):
        # Never dies, dies at0, dies at2, born at1, born after observation.
        birth = np.array([0., 0., 0., 1., 3.])
        death = np.array([-1., 0., 2., -1., -1.])
        actual = active_ion_mask(np.array([0., 1., 2.]), death, birth)
        np.testing.assert_array_equal(actual, [[1, 0, 1, 0, 0], [1, 0, 1, 1, 0], [1, 0, 0, 1, 0]])
        np.testing.assert_array_equal(recorded_death_mask(death), [0, 1, 1, 0, 0])
        positions = np.zeros((3, 5, 3))
        positions[:, :, 0] = [1., 100., 3., 7., 999.]
        means = compute_stats(positions, np.array(["A+"]*5), ["A+"], actual)
        np.testing.assert_allclose(means[0]["A+"], [2., 11./3., 4.])
        self.assertFalse(bool(particle_is_active(0., 0., 0.)))
        self.assertTrue(bool(particle_is_active(1., -1., 1.)))

    def test_active_only_means_and_categories(self):
        positions = np.array([[[1., 0., 0.], [99., 0., 0.]], [[3., 0., 0.], [99., 0., 0.]]])
        mask = active_ion_mask(np.array([0., 1.]), np.array([-1., 0.]), [0., 0.])
        means = compute_stats(positions, np.array(["A+", "A+"]), ["A+"], mask)
        np.testing.assert_array_equal(means[0]["A+"], [1., 3.])
        bounds = DomainBounds(r_in=None, r_out=1., z_min=0., z_max=2.)
        reasons = classify_ions(np.zeros((3, 3)), np.array([0., -1., -1.]), bounds, 0.02, False,
                                birth_times=np.array([0., 0., 3.]), observation_time=1.)
        self.assertEqual(reasons.tolist(), ["other", "alive", "unborn"])

    def test_full_and_compact_final_population(self):
        with tempfile.TemporaryDirectory() as directory:
            for compact in [False, True]:
                p = Path(directory) / ("compact.h5" if compact else "full.h5")
                with h5py.File(p, "w") as f:
                    f["metadata/completion/final_time_s"] = 2.
                    g = f.create_group("analysis/minimal_transport" if compact else "trajectory")
                    if compact:
                        g["species_id_indices"] = np.zeros(5, dtype=np.uint32)
                        g.create_dataset("species_pool", data=np.array(["A+"], dtype=h5py.string_dtype()))
                        g["ion_time_s"] = np.full(5, 2.)
                    else:
                        g.create_dataset("species_ids", data=np.array([["A+"]*5], dtype=h5py.string_dtype()))
                        g["time"] = [1.]
                    lifecycle = g if compact else f.create_group("ions")
                    lifecycle["birth_time_s"] = [0., 0., 0., 1., 3.]
                    lifecycle["death_time_s"] = [-1., 0., 2., -1., -1.]
                self.assertEqual(build_report(p)["active_ions_final"], 2)
                if compact:
                    with h5py.File(p, "r+") as f:
                        f["analysis/minimal_transport/active"] = np.array([1, 0, 0, 1, 1], dtype=np.uint8)
                        f["analysis/minimal_transport/born"] = np.array([1, 1, 1, 1, 0], dtype=np.uint8)
                    self.assertEqual(build_report(p)["active_ions_final"], 2)

    def test_nonfinite_lifecycle_rejected(self):
        with self.assertRaises(ValueError):
            particle_is_active(1., np.nan)
        with self.assertRaises(ValueError):
            active_ion_mask(np.array([0.]), np.array([-1., -1.]), [0.])


if __name__ == "__main__":
    unittest.main()
