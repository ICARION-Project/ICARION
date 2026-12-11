# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Native solve -> coefficients -> CPU RK4 -> HDF5, including physical contact."""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path

import h5py
import numpy as np


@contextmanager
def workspace(path):
    if path is None:
        with tempfile.TemporaryDirectory(prefix="icarion native workflow ") as directory:
            yield Path(directory)
    else:
        path=path.resolve();path.mkdir(parents=True,exist_ok=False);yield path


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--repo-root", type=Path, required=True)
    parser.add_argument("--icarion", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    root = args.repo_root.resolve()
    with workspace(args.output) as output:
        field = json.loads((root / "examples/fieldsolver/fem_tet_p2_unit_cube.json").read_text())
        f = field["fieldsolver"]
        f["geometry"]["mesh_file"] = str(root / "examples/fieldsolver/meshes/unit_cube_tet.msh")
        geometry = {"contract": "analytic_physical_mesh_intersection_v1",
                    "reference_box_m": [[0, 0, 0], [1, 1, 1]],
                    "maximum_conductor_deviation_m": 0., "reference_boundary_tags": [3, 4, 5, 6],
                    "conductors": [
                        {"id": "bottom", "kind": "halfspaces", "planes": [[0, 0, 1, 0]],
                         "boundary_tags": [1]},
                        {"id": "top", "kind": "halfspaces", "planes": [[0, 0, -1, -1]],
                         "boundary_tags": [2]},
                    ]}
        f["outputs"] = [{"id": "native", "kind": "native_tetrahedral",
                         "path": str(output / "native.h5"), "geometry_contract": geometry}]
        (output / "fieldsolver.json").write_text(json.dumps(field))
        for contact in (False, True):
            sim = json.loads((root / "examples/fieldsolver/einzel_lens/simulation_reference.json").read_text())
            sim["species_database"] = str(root / "data/species_database_v1.json")
            if contact:
                sim.pop("fieldsolver_preprocessing")
            else:
                sim["fieldsolver_preprocessing"] = {"solves": [{"config": str(output / "fieldsolver.json")}]}
            sim["simulation"].update(total_time_s=2e-8 if contact else 2e-6,
                                     dt_s=1e-9 if contact else 1e-8, write_interval=1)
            sim["output"].update(folder=str(output / ("contact" if contact else "interior")))
            species = sim["ions"]["species"][0]
            species["count"] = 4
            species["position"].update(center=[.25, .25, .0002 if contact else .5],
                                       radius=1e-5, length=1e-7)
            species["velocity"].update(energy_eV=150 if contact else .1,
                                       direction=[0, 0, -1], spread_angle_deg=0.)
            domain = sim["domains"][0]
            domain["geometry"].update(origin_m=[0, 0, 0], radius_m=1., length_m=1.)
            domain["fields"]["field_array_terms"] = [{"file": str(output / "native.h5"),
                "scale_type": "Constant", "constant_V": 1., "field_evaluation_method": "native_fem",
                "outside_grid_policy": "error", "field_derived_from_potential": True}]
            config = output / f"simulation_{contact}.json"
            config.write_text(json.dumps(sim))
            result = subprocess.run([str(args.icarion.resolve()), str(config)], cwd=output,
                                    env=dict(os.environ, OMP_NUM_THREADS="1"),
                                    capture_output=True, text=True)
            (output / f"simulation_{contact}.log").write_text(result.stdout + result.stderr)
            assert result.returncode == 0, result.stdout + result.stderr
            with h5py.File(Path(sim["output"]["folder"]) / "trajectories.h5") as h:
                positions = h["trajectory/positions"][:]
                velocities = h["trajectory/velocities"][:]
                assert np.isfinite(positions).all() and np.isfinite(velocities).all()
                death = h["ions/death_time_s"][:]
                if contact:
                    initial_z = h["ions/initial_pos_z"][:]
                    initial_vz = h["ions/initial_vel_z"][:]
                    mass = h["metadata/species/mass_kg"][0]
                    charge = h["metadata/species/charge_C"][0]
                    assert np.isfinite(mass) and mass > 0
                    acceleration = charge / mass  # E_z=-1 V/m, positive ion
                    expected = 2 * initial_z / (np.sqrt(initial_vz**2 + 2 * acceleration * initial_z)
                                               - initial_vz)
                    # 1 pm event localization is <3e-17 s at this speed;
                    # binary64 integration/serialization is covered by 2e-16 s.
                    np.testing.assert_allclose(death, expected, rtol=2e-9, atol=2e-16)
                    np.testing.assert_allclose(positions[-1, :, 2], 0., rtol=0, atol=1e-12)
                else:
                    assert np.all(death < 0)
                    assert np.all(positions[-1, :, 2] < positions[0, :, 2])
            with h5py.File(output / "native.h5") as h:
                assert "native_tet/potential_V" in h and "Ex" not in h
        # A native provider in a later domain must not evade the engine's
        # restricted physical-contact path by looking only at registry zero.
        negative=json.loads((output / "simulation_True.json").read_text())
        native_domain=negative["domains"][0]
        native_domain["name"]="native_second"
        first=json.loads(json.dumps(native_domain))
        first["name"]="analytical_first"
        first["fields"]["field_array_terms"]=[]
        first["geometry"]["origin_m"]=[0,0,2]
        negative["domains"]=[first,native_domain]
        negative["output"]["folder"]=str(output / "unsupported_domains")
        path=output / "unsupported_domains.json";path.write_text(json.dumps(negative))
        result=subprocess.run([str(args.icarion.resolve()),str(path)],cwd=output,capture_output=True,text=True)
        (output / "unsupported_domains.log").write_text(result.stdout+result.stderr)
        assert result.returncode != 0 and "native_fem currently requires a single domain" in result.stdout+result.stderr
        print("PASS: native preprocessing, explicit provider, interior motion, matched four-ion contact, HDF5")


if __name__ == "__main__":
    main()
