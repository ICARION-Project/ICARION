# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Real builder/solver/runtime replay and negative-plan tests in a relocated project."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import h5py
import numpy as np


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", required=True, type=Path)
    parser.add_argument("--fieldsolver", required=True, type=Path)
    parser.add_argument("--icarion", required=True, type=Path)
    args = parser.parse_args()
    root = args.repo_root.resolve()
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="icarion portable project ") as directory:
        project = Path(directory) / "project with spaces"
        project.mkdir()
        examples = root / "examples/fieldsolver/end_to_end"
        sim = json.loads((examples / "simulation.json").read_text())
        sim["output"]["embed_field_arrays"] = True  # Exercise explicit self-contained output.
        field = json.loads((examples / "fieldsolver.json").read_text())
        sim["species_database"] = str(root / "data/species_database_v1.json")
        sim["fieldsolver_preprocessing"]["geometry_builds"][0]["spec"] = "spec.json"
        (project / "spec.json").write_bytes((root / "examples/fieldsolver/geometry_build/unit_cube_occ.json").read_bytes())
        def write(name, data):
            (project / name).write_text(json.dumps(data), encoding="utf-8")
        write("simulation.json", sim)
        write("fieldsolver.json", field)
        def run(*command, success=True):
            # ICARION emits UTF-8, independently of the Windows ANSI code page.
            # Preserve readable diagnostics even for non-UTF-8 OS error text.
            p = subprocess.run([str(x) for x in command], cwd=directory, env=env,
                               capture_output=True, text=True, encoding="utf-8", errors="replace")
            assert (p.returncode == 0) == success, p.stdout + p.stderr
            return p
        run(args.icarion, project / "simulation.json", "--dry-run")
        assert not (project / "results").exists(), "Dry-run produced side effects"
        run(args.icarion, project / "simulation.json")
        output = project / "results/field.h5"
        with h5py.File(output) as h:
            assert np.all(h["valid_mask"][:] == 1)
            assert np.max(np.abs(h["Ez"][:] + 1)) < 1e-8
            for dataset in h["fieldsolver_provenance"].values():
                assert hashlib.sha256(dataset[:].tobytes()).hexdigest() == dataset.attrs["sha256"]
            assert {"resolved_config", "mesh", "geometry", "geometry_build_spec"} <= set(h["fieldsolver_provenance"])
        with h5py.File(project / "results/trajectories.h5") as h:
            assert h["trajectory/positions"].shape == (11, 10, 3)
            assert np.all(np.isfinite(h["trajectory/positions"][:]))
            blob = h["metadata/reproducibility/input_blobs/field_arrays/blob_0"][:].tobytes()
            assert blob == output.read_bytes()
            np.testing.assert_allclose(h["trajectory/time"][-1], 1e-7, rtol=1e-12, atol=0)
        # Real JSON/runtime/HDF5 horizon contract for both fixed and adaptive
        # integration. Reuse the solved field; no extra geometry solves needed.
        for method in ("RK4", "RK45"):
            for horizon in (1e-7, 2.5e-9, 1.00001e-9):
                endpoint = json.loads(json.dumps(sim))
                endpoint.pop("fieldsolver_preprocessing")
                endpoint["simulation"].update(integrator=method, total_time_s=horizon,
                                               write_interval=1)
                endpoint["physics"]["collision_model"] = "NoCollisions"
                endpoint["output"]["trajectory_file"] = "endpoint.h5"
                write("endpoint.json", endpoint)
                run(args.icarion, project / "endpoint.json")
                with h5py.File(project / "results/endpoint.h5") as h:
                    times = h["trajectory/time"][:]
                    assert np.all(np.diff(times) > 0)
                    assert np.all(times <= horizon * (1 + 1e-12))
                    np.testing.assert_allclose(times[-1], horizon, rtol=1e-12, atol=0)
                    for name in ("positions", "velocities"):
                        assert np.all(np.isfinite(h[f"trajectory/{name}"][:]))
        replay = project / "replay"
        run(sys.executable, root / "tools/fieldsolver_replay.py", output, "--output-dir", replay)
        run(args.fieldsolver, "--config", replay / "fieldsolver.json")
        with h5py.File(output) as original, h5py.File(replay / "replayed-0.h5") as repeated:
            for name in ["phi", "Ex", "Ey", "Ez", "valid_mask"]:
                np.testing.assert_allclose(original[name][:], repeated[name][:], rtol=1e-12, atol=1e-12)
        # Never overwrite an existing project, and reject corrupt snapshots before
        # creating an extraction directory.
        run(sys.executable, root / "tools/fieldsolver_replay.py", output, "--output-dir", replay, success=False)
        corrupt = project / "corrupt.h5"
        corrupt.write_bytes(output.read_bytes())
        with h5py.File(corrupt, "r+") as h:
            snapshot = h["fieldsolver_provenance/resolved_config"]
            snapshot[0] = int(snapshot[0]) ^ 1
        bad_replay = project / "bad replay"
        run(sys.executable, root / "tools/fieldsolver_replay.py", corrupt, "--output-dir", bad_replay, success=False)
        assert not bad_replay.exists()
        # Reproduce the audit's ring-stack conductor leak in both export formats.
        rings = json.loads((root / "examples/fieldsolver/rotational_ring_stack_fd.json").read_text())
        rings["fieldsolver"]["path_base"] = "config"
        rings["fieldsolver"]["outputs"][0]["path"] = "rings.h5"
        rings["fieldsolver"]["outputs"].append({"id": "native", "kind": "rotational_symmetric_rz", "path": "rings-rz.h5"})
        write("rings.json", rings)
        run(args.fieldsolver, "--config", project / "rings.json")
        with h5py.File(project / "rings.h5") as h:
            x, y, z = np.meshgrid(h["x"][:], h["y"][:], h["z"][:], indexing="ij")
            radius = np.hypot(x, y)
            solid = np.zeros(radius.shape, dtype=bool)
            for electrode in rings["fieldsolver"]["geometry"]["embedded_electrodes"]:
                solid |= ((radius > electrode["r_min_m"]) & (radius < electrode["r_max_m"])
                          & (z > electrode["z_min_m"]) & (z < electrode["z_max_m"]))
            assert solid.sum() == 8804
            assert not np.any(h["valid_mask"][:][solid])
            assert np.all(np.isnan(h["phi"][:][solid]))
        with h5py.File(project / "rings-rz.h5") as h:
            masked = h["valid_mask"][:] == 0
            assert np.any(masked)
            for name in ["phi", "Er", "Ez"]:
                assert np.all(np.isnan(h[name][:][masked]))
                assert np.all(np.isfinite(h[name][:][~masked]))
            assert h.attrs["solver_mean_potential_update_V"] <= rings["fieldsolver"]["numerics"]["tolerance"]
            assert np.isfinite(h.attrs["solver_maximum_pde_residual_V_per_m2"])
        # External FieldSolver maps + explicit free-space direct SC are supported.
        coupled = json.loads(json.dumps(sim))
        coupled.pop("fieldsolver_preprocessing")
        coupled["physics"]["enable_space_charge"] = True
        coupled["physics"]["space_charge_model"] = "direct"
        coupled["simulation"].update(total_time_s=4e-9, dt_s=1e-9, write_interval=1)
        coupled["output"]["trajectory_file"] = "direct-sc.h5"
        write("coupled.json", coupled)
        run(args.icarion, project / "coupled.json")
        with h5py.File(project / "results/direct-sc.h5") as h:
            assert np.all(np.isfinite(h["trajectory/positions"][:]))
            assert h["metadata/config/space_charge_selected_model"][()].decode() == "direct"
            assert h["metadata/config/space_charge_field_snapshots"][()].decode() == "not_recorded"
            assert "sc_energy_kinetic_J" not in h["trajectory"]
        # Experimental P1 fixed-electrode FEM reaction model: actual JSON ->
        # factory -> RK stages -> trajectory/provenance HDF5, no injected model.
        reaction_field = json.loads(json.dumps(field))
        reaction_field["fieldsolver"]["element_order"] = 1
        reaction_field["fieldsolver"]["boundaries"] = [
            {"target": target, "type": "dirichlet", "potential_V": 0.0}
            for target in ("bottom", "top", "side_walls")
        ]
        reaction_field["fieldsolver"]["outputs"][0]["path"] = "results/reaction-field.h5"
        write("reaction-fieldsolver.json", reaction_field)
        run(args.fieldsolver, "--config", project / "reaction-fieldsolver.json")
        reaction = json.loads(json.dumps(coupled))
        reaction["physics"].update(space_charge_model="fem_reaction",
                                    space_charge_fieldsolver_config="reaction-fieldsolver.json")
        reaction["domains"][0]["fields"]["field_array_terms"][0]["file"] = "results/reaction-field.h5"
        reaction["output"]["trajectory_file"] = "fem-reaction.h5"
        reaction["output"]["space_charge_energy"] = True
        # Exercise more than one buffered flush, including the final snapshot.
        reaction["simulation"].update(total_time_s=6e-8, dt_s=1e-9, write_interval=1)
        write("reaction.json", reaction)
        run(args.icarion, project / "reaction.json")
        with h5py.File(project / "results/fem-reaction.h5") as h:
            assert h["metadata/config/space_charge_selected_model"][()].decode() == "fem_reaction"
            assert h["metadata/config/space_charge_force_contract"][()].decode() == "p1_reaction_energy_gradient_adjoint_v1"
            assert "verified_FieldSolver_mesh" in h["metadata/config/space_charge_boundary_contract"][()].decode()
            assert len(h["metadata/config/space_charge_coupling_sha256"][()].decode()) == 64
            assert np.all(np.isfinite(h["trajectory/positions"][:]))
            np.testing.assert_allclose(h["trajectory/time"][-1], 6e-8, rtol=1e-12, atol=0)
            count = len(h["trajectory/time"])
            assert count > 50
            for name in ("sc_energy_kinetic_J", "sc_energy_pair_J", "sc_energy_induced_J",
                         "kinetic_plus_sc_energy_J", "sc_energy_active_particles"):
                assert h[f"trajectory/{name}"].shape == (count,)
                assert np.all(np.isfinite(h[f"trajectory/{name}"][:]))
            assert "not_total_energy" in h["metadata/config/space_charge_energy_contract"][()].decode()
            kinetic = h["trajectory/sc_energy_kinetic_J"][:]
            pair = h["trajectory/sc_energy_pair_J"][:]
            induced = h["trajectory/sc_energy_induced_J"][:]
            np.testing.assert_allclose(h["trajectory/kinetic_plus_sc_energy_J"][:], kinetic+pair+induced,
                                       rtol=1e-14, atol=0)
            assert np.all(kinetic >= 0)
            assert np.all(induced < 0)
            positions = h["trajectory/positions"][:]
            velocities = h["trajectory/velocities"][:]
            charges = h["ions/charge_C"][:]
            names = [name.decode() for name in h["metadata/species/names"][:]]
            mass_map = dict(zip(names, h["metadata/species/mass_kg"][:]))
            masses = np.array([mass_map[name.decode()] for name in h["ions/initial_species_id"][:]])
            np.testing.assert_allclose(kinetic, 0.5*np.sum(masses[None, :]*np.sum(velocities**2, axis=2), axis=1),
                                       rtol=1e-12, atol=0)
            expected_pair = np.zeros(count)
            for i in range(len(charges)):
                for j in range(i+1, len(charges)):
                    expected_pair += 8.987551787e9 * charges[i]*charges[j] / np.linalg.norm(
                        positions[:, i, :]-positions[:, j, :], axis=1)
            np.testing.assert_allclose(pair, expected_pair, rtol=1e-12, atol=0)
            assert np.all(h["trajectory/sc_energy_active_particles"][:] == len(charges))
            for dataset in h["space_charge_provenance"].values():
                assert hashlib.sha256(dataset[:].tobytes()).hexdigest() == dataset.attrs["sha256"]
        # Driven fixed-electrode workflow with delayed birth and domain absorption.
        # The transport boundary is inside the vacuum mesh: this is not a test
        # of continuous electrode-impact detection. Do not assert energy conservation.
        faces = ("x_min", "x_max", "y_min", "y_max", "z_min", "z_max")
        driven_spec = {
            "fieldsolver_geometry_build_version": "1.0.0", "name": "isolated_electrode",
            "mesh": {"size_m": 0.15, "selector_tolerance_m": 1e-8},
            "objects": [
                {"id": "box", "type": "box", "min_m": [0, 0, 0], "max_m": [1, 1, 1]},
                {"id": "electrode", "type": "box", "min_m": [0.7, 0.4, 0.4], "max_m": [0.8, 0.6, 0.6]}],
            "operations": [{"id": "vacuum", "type": "difference", "base": "box", "tools": ["electrode"]}],
            "physical_groups": [
                *[{"id": face+"_surface", "object": "vacuum", "surface": face} for face in faces],
                {"id": "inner_surface", "object": "vacuum", "bbox_m": [0.699, 0.399, 0.399, 0.801, 0.601, 0.601]},
                {"id": "volume", "dimension": 3, "object": "vacuum"}],
            "electrodes": [*[{"id": "wall_"+face, "physical_group": face+"_surface"} for face in faces],
                           {"id": "inner", "physical_group": "inner_surface"}],
            "boundary_groups": [{"id": "outer", "members": ["wall_"+face for face in faces]}],
        }
        write("driven-spec.json", driven_spec)
        run(sys.executable, root / "tools/fieldsolver_geometry_build.py", project / "driven-spec.json",
            "--mesh-output", project / "results/driven.msh", "--geometry-output", project / "results/driven-geometry.json")
        driven_field = json.loads(json.dumps(reaction_field))
        driven_field["fieldsolver"]["geometry"]["path"] = "results/driven-geometry.json"
        driven_field["fieldsolver"]["boundaries"] = [
            {"target": "outer", "type": "dirichlet", "potential_V": 0.0},
            {"target": "inner", "type": "dirichlet", "potential_V": 1.0}]
        driven_field["fieldsolver"]["outputs"][0]["grid"]["x_m"] = [0.25, 0.45, 0.65]
        driven_field["fieldsolver"]["outputs"][0]["path"] = "results/driven-field.h5"
        write("driven-fieldsolver.json", driven_field)
        run(args.fieldsolver, "--config", project / "driven-fieldsolver.json")
        write("population.json", {"ions": [
            {"species": "H3O+", "pos": [0.49, 0.50, 0.50], "vel": [0, 0, 0], "birth_time": 0},
            {"species": "H3O+", "pos": [0.51, 0.50, 0.50], "vel": [0, 0, 0], "birth_time": 2e-8},
            {"species": "H3O+", "pos": [0.5999, 0.50, 0.50], "vel": [10000, 0, 0], "birth_time": 0},
        ]})
        driven = json.loads(json.dumps(reaction))
        driven["physics"]["space_charge_fieldsolver_config"] = "driven-fieldsolver.json"
        driven["ions"] = {"from_file": "population.json"}
        driven["physics"]["collision_model"] = "NoCollisions"
        # Environment schema requires positive pressure even with collisions disabled.
        driven["domains"][0]["env"]["pressure_Pa"] = 1.0
        driven["domains"][0]["boundary"] = {"type": "absorption"}
        driven_terms = [
            {"file": "results/driven-field.h5", "scale_type": "Constant", "constant_V": 2.0,
             "field_evaluation_method": "trilinear_phi_gradient"},
            {"file": "results/driven-field.h5", "scale_type": "RF", "frequency_Hz": 1e7,
             "phase_rad": 0.3, "field_evaluation_method": "trilinear_phi_gradient"},
        ]
        driven["domains"][0]["fields"] = {
            "field_array_terms": driven_terms, "RF": {"voltage_V": 3.0, "frequency_Hz": 1e7}}
        final_velocities = []
        for dc_scale, amplitude in ((0.0, 0.0), (2.0, 0.0), (2.0, 3.0)):
            driven_terms[0]["constant_V"] = dc_scale
            driven["domains"][0]["fields"]["RF"]["voltage_V"] = amplitude
            driven["output"]["trajectory_file"] = f"driven-{dc_scale}-{amplitude}.h5"
            write("driven.json", driven)
            run(args.icarion, project / "driven.json")
            with h5py.File(project / f"results/driven-{dc_scale}-{amplitude}.h5") as h:
                times = h["trajectory/time"][:]
                assert np.all(np.diff(times) > 0)
                np.testing.assert_allclose(times[-1], 6e-8, rtol=1e-12, atol=0)
                positions = h["trajectory/positions"][:]
                velocities = h["trajectory/velocities"][:]
                births = h["ions/birth_time_s"][:]
                deaths = h["ions/death_time_s"][:]
                assert births[1] == 2e-8
                assert 0 < deaths[2] < times[-1]
                assert deaths[0] < 0 and deaths[1] < 0
                active = (times[:, None] >= births) & ((deaths < 0) | (times[:, None] < deaths))
                counts = h["trajectory/sc_energy_active_particles"][:]
                for name in ("sc_energy_kinetic_J", "sc_energy_pair_J", "sc_energy_induced_J",
                             "kinetic_plus_sc_energy_J"):
                    assert h[f"trajectory/{name}"].shape == times.shape
                    assert np.all(np.isfinite(h[f"trajectory/{name}"][:]))
                np.testing.assert_array_equal(counts, active.sum(axis=1))
                assert set(counts) == {1, 2}
                names = [name.decode() for name in h["metadata/species/names"][:]]
                mass_map = dict(zip(names, h["metadata/species/mass_kg"][:]))
                masses = np.array([mass_map[name.decode()] for name in h["ions/initial_species_id"][:]])
                charges = h["ions/charge_C"][:]
                expected_kinetic = np.sum(np.where(active, 0.5*masses*np.sum(velocities**2, axis=2), 0), axis=1)
                expected_pair = np.zeros(len(times))
                for i in range(len(charges)):
                    for j in range(i+1, len(charges)):
                        included = active[:, i] & active[:, j]
                        expected_pair[included] += 8.987551787e9*charges[i]*charges[j]/np.linalg.norm(
                            positions[included, i]-positions[included, j], axis=1)
                np.testing.assert_allclose(h["trajectory/sc_energy_kinetic_J"][:], expected_kinetic, rtol=1e-12, atol=0)
                np.testing.assert_allclose(h["trajectory/sc_energy_pair_J"][:], expected_pair, rtol=1e-12, atol=0)
                induced = h["trajectory/sc_energy_induced_J"][:]
                assert np.all(np.isfinite(induced))
                np.testing.assert_allclose(h["trajectory/kinetic_plus_sc_energy_J"][:],
                                           expected_kinetic+expected_pair+induced, rtol=1e-12, atol=0)
                assert np.all(np.isfinite(positions[active]))
                assert np.all(np.isfinite(velocities[active]))
                final_velocities.append(velocities[-1, :2].copy())
        assert np.max(np.abs(final_velocities[1]-final_velocities[0])) > 1e-3, "DC drive had no observable effect"
        assert np.max(np.abs(final_velocities[2]-final_velocities[1])) > 1e-3, "RF drive had no observable effect"
        # Energy diagnostics fail closed for invalid types and unsupported modes.
        for key, value in (("space_charge_energy", "yes"), ("trajectory_mode", "minimal")):
            invalid = json.loads(json.dumps(reaction))
            invalid["output"][key] = value
            write("invalid-energy.json", invalid)
            failure = run(args.icarion, project / "invalid-energy.json", "--dry-run", success=False)
            assert "space_charge_energy" in failure.stdout + failure.stderr
        invalid = json.loads(json.dumps(coupled))
        invalid["output"]["space_charge_energy"] = True
        write("invalid-energy.json", invalid)
        failure = run(args.icarion, project / "invalid-energy.json", "--dry-run", success=False)
        assert "space_charge_energy" in failure.stdout + failure.stderr
        # CLI override must agree with the parsed configuration and HDF5 metadata.
        run(args.icarion, project / "reaction.json", "--set", "output.space_charge_energy=false",
            "--set", "output.trajectory_file=energy-disabled.h5")
        with h5py.File(project / "results/energy-disabled.h5") as h:
            assert "sc_energy_pair_J" not in h["trajectory"]
            assert not h["metadata/config/space_charge_energy_enabled"][()]
        # A different basis amplitude is allowed on the same fixed-electrode mesh.
        for boundary in reaction_field["fieldsolver"]["boundaries"]:
            boundary["potential_V"] = 1.0
        write("reaction-fieldsolver.json", reaction_field)
        run(args.icarion, project / "reaction.json")
        # Corrupt embedded bytes must be rejected before creating an output file.
        bad_field = project / "results/corrupt-reaction-field.h5"
        bad_field.write_bytes((project / "results/reaction-field.h5").read_bytes())
        with h5py.File(bad_field, "r+") as h:
            data = h["fieldsolver_provenance/mesh"]
            data[0] = int(data[0]) ^ 1
        reaction["domains"][0]["fields"]["field_array_terms"][0]["file"] = "results/corrupt-reaction-field.h5"
        reaction["output"]["trajectory_file"] = "must-not-exist.h5"
        write("reaction.json", reaction)
        failure = run(args.icarion, project / "reaction.json", success=False)
        assert "checksum mismatch" in failure.stdout + failure.stderr
        assert not (project / "results/must-not-exist.h5").exists()
        # Even valid embedded hashes cannot hide a different current mesh.
        reaction["domains"][0]["fields"]["field_array_terms"][0]["file"] = "results/reaction-field.h5"
        mesh_file = project / "results/mesh.msh"
        original_mesh = mesh_file.read_bytes()
        mesh_file.write_bytes(original_mesh + b"\n")
        write("reaction.json", reaction)
        failure = run(args.icarion, project / "reaction.json", success=False)
        assert "mesh SHA256 mismatch" in failure.stdout + failure.stderr
        geometry_path = project / "results/geometry.json"
        original_geometry = geometry_path.read_bytes()
        geometry = json.loads(original_geometry)
        geometry["mesh_manifest"]["sha256"] = hashlib.sha256(mesh_file.read_bytes()).hexdigest()
        geometry_path.write_text(json.dumps(geometry))
        failure = run(args.icarion, project / "reaction.json", success=False)
        assert "contracts differ" in failure.stdout + failure.stderr, failure.stdout + failure.stderr
        mesh_file.write_bytes(original_mesh)
        geometry_path.write_bytes(original_geometry)
        # Grid SC must not silently replace the FieldSolver electrodes by a cylinder.
        coupled["physics"]["space_charge_model"] = "grid"
        write("coupled.json", coupled)
        run(args.icarion, project / "coupled.json", "--dry-run", success=False)
        # The explicit grounded-domain model works without external FieldArray geometry.
        coupled["domains"][0]["fields"] = {}
        coupled["physics"]["space_charge_grid_nodes"] = 16
        coupled["output"]["trajectory_file"] = "grid-sc.h5"
        write("coupled.json", coupled)
        run(args.icarion, project / "coupled.json")
        with h5py.File(project / "results/grid-sc.h5") as h:
            assert np.all(np.isfinite(h["trajectory/positions"][:]))
            assert h["metadata/config/space_charge_grid_nodes"][()] == 16
            assert h["metadata/config/space_charge_selected_model"][()].decode() == "grid"
        # The same public validation command must reject a bad referenced solve.
        field["fieldsolver"]["numerics"] = "invalid"
        write("fieldsolver.json", field)
        run(args.icarion, project / "simulation.json", "--validate-config", success=False)
        sim["fieldsolver_preprocessing"]["solves"] = "invalid"
        write("simulation.json", sim)
        run(args.icarion, project / "simulation.json", "--dry-run", success=False)
    print("FieldSolver portable project, provenance replay and validation: PASS")


if __name__ == "__main__":
    main()
