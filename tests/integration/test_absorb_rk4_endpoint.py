# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Exercise numerical field absorption before RK4 commits an unsupported endpoint."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import h5py
import numpy as np


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", required=True, type=Path)
    parser.add_argument("--icarion", required=True, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="icarion absorb endpoint ") as directory:
        root = Path(directory)
        shutil.copy2(args.repo_root / "data/species_database_v1.json",
                     root / "species_database_v1.json")
        # H3O+ mass comes from the species database; conversion constants
        # match src/utils/constants.h. The map gives acceleration -100*x.
        charge_to_mass = 1.602176634e-19 / (19.02 * 1.66053906660e-27)
        with h5py.File(root / "field.h5", "w") as field:
            field["x"] = [0.0, 1.0]
            field["y"] = [-1.0, 1.0]
            field["z"] = [0.0, 1.0]
            electric_x = np.zeros((2, 2, 2))
            electric_x[:, :, 1] = -100.0 / charge_to_mass
            field["Ex"] = electric_x
            field["Ey"] = np.zeros_like(electric_x)
            field["Ez"] = np.zeros_like(electric_x)
        config = {
            "path_base": "config",
            "simulation": {"total_time_s": 0.2, "dt_s": 0.1, "write_interval": 1,
                           "integrator": "RK4", "enable_gpu": False,
                           "enable_openmp": False, "rng_seed": 42},
            "physics": {"collision_model": "NoCollisions", "enable_reactions": False,
                        "enable_space_charge": False},
            "output": {"folder": "results", "trajectory_file": "trajectories.h5",
                       "trajectory_mode": "full", "print_progress": False},
            "species_database": "species_database_v1.json",
            "ions": {"from_file": "ions.json"},
            "domains": [{"name": "one", "instrument": "IMS",
                         "geometry": {"origin_m": [0, 0, 0], "length_m": 1.0,
                                      "radius_m": 2.0},
                         "boundary": {"type": "Absorption"},
                         "env": {"temperature_K": 300.0, "pressure_Pa": 1.0,
                                 "gas_species": "N2", "gas_velocity_m_s": [0, 0, 0]},
                         "fields": {"field_array_terms": [
                             {"file": "field.h5", "scale_type": "Constant",
                              "constant_V": 1.0, "outside_grid_policy": "absorb"}
                         ]}}],
        }
        def run(case, particles, parallel=False, success=True):
            config["simulation"]["enable_openmp"] = parallel
            config["output"]["folder"] = f"results_{case}"
            (root / "ions.json").write_text(json.dumps({"ions": particles}))
            path = root / f"simulation_{case}.json"
            path.write_text(json.dumps(config))
            env = dict(os.environ, OMP_NUM_THREADS="4" if parallel else "1")
            result = subprocess.run([str(args.icarion), str(path)], cwd=root, env=env,
                                    capture_output=True, text=True)
            assert (result.returncode == 0) == success, result.stdout + result.stderr
            return result
        endpoint_ion = {"species": "H3O+", "pos": [0.5, 0, 0.5], "vel": [10, 0, 0]}
        unaffected_ion = {"species": "H3O+", "pos": [0, 0, 0.5], "vel": [0, 0, 0]}
        records = []
        for case, parallel in (("serial", False), ("openmp", True)):
            run(case, [endpoint_ion, unaffected_ion], parallel)
            with h5py.File(root / f"results_{case}/trajectories.h5") as output:
                assert output["metadata/completion/success"][()] == 1
                np.testing.assert_array_equal(output["ions/field_boundary_status"][:], [1, 0])
                np.testing.assert_allclose(output["ions/death_time_s"][:], [0.0, -1.0], atol=1e-14)
                positions = output["trajectory/positions"][-1]
                velocities = output["trajectory/velocities"][-1]
                np.testing.assert_allclose(positions[0], endpoint_ion["pos"], atol=1e-12)
                np.testing.assert_allclose(velocities[0], endpoint_ion["vel"], atol=1e-12)
                np.testing.assert_allclose(positions[1], unaffected_ion["pos"], atol=1e-12)
                assert output["trajectory/time"][-1] >= 0.2
                records.append((positions.copy(), velocities.copy(),
                                output["ions/death_time_s"][:]))
        for serial, parallel in zip(*records):
            np.testing.assert_array_equal(serial, parallel)
        intermediate = {"species": "H3O+", "pos": [0.9, 0, 0.5], "vel": [10, 0, 0]}
        run("intermediate", [intermediate, unaffected_ion])
        with h5py.File(root / "results_intermediate/trajectories.h5") as output:
            np.testing.assert_array_equal(output["ions/field_boundary_status"][:], [1, 0])
            np.testing.assert_allclose(output["ions/death_time_s"][:], [0.0, -1.0], atol=1e-14)
            np.testing.assert_allclose(output["trajectory/positions"][-1, 0],
                                       intermediate["pos"], atol=1e-12)
        # A masked node invalidates the weighted endpoint stencil, while
        # every RK4 stage remains supported.
        with h5py.File(root / "field_masked.h5", "w") as field:
            field.attrs.update({
                "icarion_artifact_type": "field_array",
                "field_array_format_version": "1.0.0",
                "coordinate_system": "cartesian", "axis_order": "x,y,z",
                "storage_order": "C", "indexing_semantics": "field[ix,iy,iz]",
                "electric_field_convention": "E=-grad(phi)",
                "validity_semantics": "valid_mask=1:usable;0:invalid",
                "invalid_value_semantics": "NaN where valid_mask=0",
                "units_coordinates": "m", "units_field": "V/m",
                "units_potential": "V", "icarion_version": "1.2.0",
                "git_hash": "endpoint-test",
            })
            for name, values in (("x", [0.0, 1.0, 2.0]),
                                 ("y", [-1.0, 1.0]), ("z", [0.0, 1.0])):
                field[name] = values
                field[name].attrs["units"] = "m"
            mask = np.ones((3, 2, 2), dtype="u1")
            mask[2] = 0
            field["valid_mask"] = mask
            for name in ("Ex", "Ey", "Ez"):
                values = np.zeros((3, 2, 2))
                if name == "Ex":
                    values[1] = -100.0 / charge_to_mass
                values[2] = np.nan
                field[name] = values
                field[name].attrs.update({"units": "V/m", "component": name[-1].lower()})
        config["domains"][0]["fields"]["field_array_terms"][0]["file"] = "field_masked.h5"
        run("masked_endpoint", [endpoint_ion, unaffected_ion])
        with h5py.File(root / "results_masked_endpoint/trajectories.h5") as output:
            np.testing.assert_array_equal(output["ions/field_boundary_status"][:], [2, 0])
            np.testing.assert_allclose(output["ions/death_time_s"][:], [0.0, -1.0], atol=1e-14)
            np.testing.assert_allclose(output["trajectory/positions"][-1, 0],
                                       endpoint_ion["pos"], atol=1e-12)
        config["domains"][0]["fields"]["field_array_terms"][0]["file"] = "field.h5"
        invalid_start = {"species": "H3O+", "pos": [1.1, 0, 0.5], "vel": [0, 0, 0]}
        failure = run("invalid_start", [invalid_start, unaffected_ion], success=False)
        assert "Ion starts an integration step outside numerical field support" in (
            failure.stdout + failure.stderr)


if __name__ == "__main__":
    main()
