#!/usr/bin/env python3
"""Small end-to-end RQMC/CRN and checkpoint regression for the IPM tool."""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

import h5py
import numpy as np


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", type=Path, required=True)
    parser.add_argument("--precompute-bin", type=Path, required=True)
    args = parser.parse_args()
    args.repo_root = args.repo_root.resolve()
    args.precompute_bin = args.precompute_bin.resolve()

    with tempfile.TemporaryDirectory(prefix="icarion_rqmc_crn_") as directory:
        root = Path(directory)
        forcefield = root / "forcefield.json"
        forcefield.write_text(json.dumps({
            "gases": {"He": {"sigma_A": 2.551, "epsilon_eV": 0.0008798,
                             "alpha_A3": 0.204956}},
            "elements": {"H": {"sigma_A": 2.261, "epsilon_eV": 0.059579817756640736},
                         "O": {"sigma_A": 2.4344, "epsilon_eV": 0.1034324933362249}},
        }), encoding="utf-8")

        def run(name: str, *extra: str, seed: str = "12345", bins: int = 3,
                threads: int = 1, stop: bool = False) -> Path:
            output = root / name
            cmd = [str(args.precompute_bin), "--input", str(args.repo_root / "data/species_database_v1.json"),
                   "--species", "H3O+", "--gas", "He", "--output", str(output),
                   "--gas-params", str(forcefield), "--element-params", str(forcefield),
                   "--n-orientations", "2", "--n-trials", "8", "--v-bins", str(bins),
                   "--v-min", "500", "--v-max", "5000", "--max-steps", "1000000",
                   "--max-non-asymptotic-frac", "0", "--threads", str(threads),
                   "--seed", seed, *extra]
            result = subprocess.run(cmd, cwd=args.repo_root, text=True, capture_output=True)
            if result.returncode != (2 if stop else 0):
                raise AssertionError(f"{name}: exit {result.returncode}\n{result.stdout}\n{result.stderr}")
            return output

        def values(path: Path, key: str) -> np.ndarray:
            with h5py.File(path, "r") as handle:
                return np.asarray(handle[key][:])

        def equal(a: Path, b: Path, key: str) -> None:
            np.testing.assert_array_equal(values(a, key), values(b, key), err_msg=key)

        # The explicit old modes reproduce the unchanged defaults.
        default = run("default.h5")
        legacy = run("legacy.h5", "--orient-grid", "qmc", "--impact-grid", "random")
        for key in ("orientations_quat", "sigma_mt_m2", "sigma_event_m2", "b_max_m"):
            equal(default, legacy, key)

        mode = ("--orient-grid", "rqmc", "--impact-grid", "rqmc", "--common-energy-samples")
        rqmc = run("rqmc.h5", *mode)
        repeat = run("repeat.h5", *mode)
        for key in ("orientations_quat", "sigma_mt_m2", "sigma_event_m2", "b_max_m"):
            equal(rqmc, repeat, key)
        other_seed = run("other_seed.h5", *mode, seed="12346")
        if np.array_equal(values(rqmc, "orientations_quat"), values(other_seed, "orientations_quat")):
            raise AssertionError("RQMC orientations did not change with the seed")
        threaded = run("threaded.h5", *mode, threads=2)
        for key in ("orientations_quat", "sigma_mt_m2", "sigma_event_m2", "b_max_m"):
            equal(rqmc, threaded, key)
        quats = values(rqmc, "orientations_quat")
        np.testing.assert_allclose(np.sum(quats * quats, axis=-1), 1, atol=1e-12)
        with h5py.File(rqmc, "r") as handle:
            pre = handle["metadata/precompute"]
            resolved = pre["resolved_options_json"][()].decode()
            for fragment in ('"impact_grid_type":"rqmc"', '"common_energy_samples":true',
                             '"orientation_grid_type":"rqmc"'):
                if fragment not in resolved.replace(" ", ""):
                    raise AssertionError(f"missing sampling metadata: {fragment}")
            if int(handle.attrs["version"]) != 1:
                raise AssertionError("numerical HDF5 format changed")

        # Endpoint-inclusive 3 and 5 point log grids share nodes 0, 2, 4.
        nested = run("nested.h5", *mode, bins=5)
        for key in ("sigma_mt_m2", "sigma_event_m2", "b_max_m"):
            np.testing.assert_array_equal(values(rqmc, key), values(nested, key)[:, ::2], err_msg=key)
        independent = ("--orient-grid", "qmc", "--impact-grid", "rqmc")
        independent_3 = run("independent_3.h5", *independent)
        independent_5 = run("independent_5.h5", *independent, bins=5)
        if np.array_equal(values(independent_3, "sigma_mt_m2"),
                          values(independent_5, "sigma_mt_m2")[:, ::2]):
            raise AssertionError("without CRN, shared velocity nodes unexpectedly reused impact samples")
        impact_other_seed = run("impact_other_seed.h5", *independent, seed="12346")
        if np.array_equal(values(independent_3, "sigma_mt_m2"),
                          values(impact_other_seed, "sigma_mt_m2")):
            raise AssertionError("impact RQMC did not change with the seed")

        compact = ("--orient-grid", "rqmc", "--impact-grid", "rqmc",
                   "--common-energy-samples", "--compact-dp-stats", "--checkpoint-cells", "1")
        uninterrupted = run("uninterrupted.h5", *compact)
        checkpoint = run("checkpoint.h5", *compact, "--stop-after-checkpoint", stop=True)
        with h5py.File(checkpoint, "r") as handle:
            if not bool(handle["metadata/completion/is_checkpoint"][()]):
                raise AssertionError("incomplete checkpoint not marked")
        def reject(*extra: str, seed: str = "12345", bins: int = 3,
                   orientations: int = 2, trials: int = 8, v_min: str = "500") -> None:
            cmd = [str(args.precompute_bin), "--input", str(args.repo_root / "data/species_database_v1.json"),
                   "--species", "H3O+", "--gas", "He", "--output", str(checkpoint),
                   "--gas-params", str(forcefield), "--element-params", str(forcefield),
                   "--n-orientations", str(orientations), "--n-trials", str(trials), "--v-bins", str(bins),
                   "--v-min", v_min, "--v-max", "5000", "--max-steps", "1000000",
                   "--max-non-asymptotic-frac", "0", "--threads", "1", "--seed", seed, *extra]
            result = subprocess.run(cmd, cwd=args.repo_root, text=True, capture_output=True)
            if result.returncode == 0:
                raise AssertionError(f"invalid command accepted: {extra}")

        reject(*compact, "--resume", seed="12346")
        reject(*compact, "--resume", bins=5)
        reject(*compact, "--resume", orientations=3)
        reject(*compact, "--resume", trials=9)
        reject(*compact, "--resume", v_min="600")
        reject("--orient-grid", "qmc", "--impact-grid", "rqmc", "--common-energy-samples",
               "--compact-dp-stats", "--checkpoint-cells", "1", "--resume")
        reject("--orient-grid", "rqmc", "--impact-grid", "random", "--common-energy-samples",
               "--compact-dp-stats", "--checkpoint-cells", "1", "--resume")
        reject("--orient-grid", "rqmc", "--impact-grid", "rqmc",
               "--compact-dp-stats", "--checkpoint-cells", "1", "--resume")
        run("checkpoint.h5", *compact, "--resume")
        for key in ("sigma_mt_m2", "sigma_event_m2", "b_max_m"):
            equal(uninterrupted, checkpoint, key)
        full = run("full.h5", *mode, "--store-full-cdf")
        for key in ("sigma_mt_m2", "sigma_event_m2", "b_max_m"):
            equal(rqmc, full, key)
        reject("--orient-grid", "invalid")
        reject("--impact-grid", "invalid")
        reject("--impact-grid")
        reject("--impact-grid", "rqmc", "--gas-model", "diatomic")
        reject("--common-energy-samples", "--scan-deflection")


if __name__ == "__main__":
    main()
