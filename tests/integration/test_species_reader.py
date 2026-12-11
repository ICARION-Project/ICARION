#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Species pool/compatibility contracts for full and compact HDF5 output."""
import importlib.util
import sys
import unittest
from pathlib import Path
import h5py
import numpy as np

root = Path(sys.argv.pop(1))
spec = importlib.util.spec_from_file_location("hdf5_utils", root / "validation/scripts/common/hdf5_utils.py")
reader = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reader)


class SpeciesReader(unittest.TestCase):
    def file(self):
        return h5py.File("reader_test", "w", driver="core", backing_store=False)

    def strings(self, f, path, values):
        f.create_dataset(path, data=np.asarray(values, dtype=h5py.string_dtype("utf-8")))

    def test_historical_strings_and_reaction_products(self):
        with self.file() as f:
            self.strings(f, "trajectory/species_ids", [["A+", "A+"], ["B+", "A+"]])
            self.strings(f, "metadata/species/names", ["A+"])
            self.assertEqual(reader.load_species_ids(f).tolist(), [["A+", "A+"], ["B+", "A+"]])

    def test_numeric_with_full_pool(self):
        with self.file() as f:
            f["trajectory/species_id_indices"] = np.array([[0, 0], [1, 0]], dtype=np.uint32)
            self.strings(f, "trajectory/species_pool", [["A+"], ["B+"]])
            self.strings(f, "metadata/species/names", ["A+"])
            self.assertEqual(reader.load_species_ids(f).tolist(), [["A+", "A+"], ["B+", "A+"]])

    def test_missing_pool_rejects_filtered_metadata_guess(self):
        with self.file() as f:
            f["trajectory/species_id_indices"] = np.array([[0, 1]], dtype=np.uint32)
            self.strings(f, "metadata/species/names", ["unrelated+", "wrong+"])
            with self.assertRaisesRegex(ValueError, "complete species pool"):
                reader.load_species_ids(f)

    def test_invalid_pool_and_indices(self):
        for names, idx in [(["A+", "A+"], [0]), ([""], [0]), (["A+"], [1]), (["A+"], [-1]), ([], [0])]:
            with self.subTest(names=names, index=idx), self.file() as f:
                f["trajectory/species_id_indices"] = np.array(idx, dtype=np.int32)
                self.strings(f, "trajectory/species_pool", names)
                with self.assertRaises(ValueError):
                    reader.load_species_ids(f)

    def test_invalid_types_and_shapes(self):
        for pool in [np.array([17]), np.array([[b"A+", b"B+"]])]:
            with self.file() as f:
                f["trajectory/species_id_indices"] = np.array([0], dtype=np.uint32)
                f["trajectory/species_pool"] = pool
                with self.assertRaises(ValueError):
                    reader.load_species_ids(f)
        with self.file() as f:
            f["trajectory/species_id_indices"] = np.array([0.0])
            self.strings(f, "trajectory/species_pool", ["A+"])
            with self.assertRaises(ValueError):
                reader.load_species_ids(f)

    def test_compact_pool_mapping(self):
        with self.file() as f:
            f["analysis/minimal_transport/species_id_indices"] = np.array([1, 0], dtype=np.uint32)
            self.strings(f, "analysis/minimal_transport/species_pool", [["A+"], ["B+"]])
            self.assertEqual(reader.load_species_ids(f).tolist(), ["B+", "A+"])

    def test_historical_numeric_requires_mapping(self):
        with self.file() as f:
            f["trajectory/species_ids"] = np.array([[1]], dtype=np.int32)
            self.strings(f, "trajectory/species_pool", ["A+", "B+"])
            self.assertEqual(reader.load_species_ids(f).tolist(), [["B+"]])


if __name__ == "__main__":
    unittest.main()
