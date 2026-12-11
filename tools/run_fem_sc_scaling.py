#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Retained Linux FEM-SC update/energy microbenchmark evidence, not a release gate."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import time

import h5py
import numpy as np


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", required=True, type=Path)
    parser.add_argument("--fieldsolver", required=True, type=Path)
    parser.add_argument("--icarion", type=Path, help="Also measure short real RK4/RK45 runs at 1k/10k ions")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--repeats", type=int, default=3, choices=range(1, 21))
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    destination = args.output_dir.resolve()
    # Refuse reuse: neither successful evidence nor partial failures get overwritten.
    destination.mkdir(parents=True, exist_ok=False)
    benchmark, fieldsolver = args.benchmark.resolve(), args.fieldsolver.resolve()
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

    def write(path, value):
        path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    def run(command, log):
        with log.open("w", encoding="utf-8") as output:
            subprocess.run([str(x) for x in command], cwd=root, env=env,
                           stdout=output, stderr=subprocess.STDOUT, check=True)

    patch = subprocess.check_output(["git", "diff", "HEAD", "--binary"], cwd=root)
    (destination / "source.diff").write_bytes(patch)
    write(destination / "provenance.json", {
        "commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip(),
        "tracked_diff_sha256": hashlib.sha256(patch).hexdigest(),
        "status": subprocess.check_output(["git", "status", "--short"], cwd=root, text=True),
        "benchmark_sha256": sha256(benchmark), "fieldsolver_sha256": sha256(fieldsolver),
        "icarion_sha256": sha256(args.icarion) if args.icarion else None,
        "runner_sha256": sha256(__file__), "platform": platform.platform(),
        "cpu": subprocess.check_output(["lscpu"], text=True),
        "threads": 1, "repeats": args.repeats,
        "scope": "update microbenchmark; optional short unit-box trajectories; no 100k claim",
    })
    results = []
    for mesh, size, counts in (("coarse", 0.5, (1000, 3000, 10000)), ("fine", 0.125, (10000,))):
        directory = destination / mesh
        directory.mkdir()
        spec = json.loads((root / "examples/fieldsolver/geometry_build/unit_cube_occ.json").read_text())
        spec["mesh"]["size_m"] = size
        write(directory / "geometry-spec.json", spec)
        run([sys.executable, root / "tools/fieldsolver_geometry_build.py", directory / "geometry-spec.json",
             "--mesh-output", directory / "mesh.msh", "--geometry-output", directory / "geometry.json"],
            directory / "geometry-build.log")
        config = json.loads((root / "examples/fieldsolver/fem_reaction/fieldsolver.json").read_text())
        config["fieldsolver"]["geometry"]["path"] = "geometry.json"
        config["fieldsolver"]["outputs"][0]["path"] = "field.h5"
        write(directory / "fieldsolver.json", config)
        run([fieldsolver, "--config", directory / "fieldsolver.json"], directory / "solve.log")
        for count in counts:
            outputs = []
            for energy in (False, True):
                stem = directory / f"n{count}-energy{int(energy)}"
                output = stem.with_suffix(".h5")
                outputs.append(output)
                run(["/usr/bin/time", "-f", "%M", "-o", stem.with_suffix(".rss-kib"),
                     benchmark, directory / "fieldsolver.json", output, count, args.repeats,
                     *(["--energy"] if energy else [])], stem.with_suffix(".jsonl"))
                rows = [json.loads(line) for line in stem.with_suffix(".jsonl").read_text().splitlines()
                        if line.startswith("{")]
                if len(rows) != args.repeats:
                    raise RuntimeError("Missing benchmark measurements")
                timing_names = [key for key in rows[0] if key.endswith("_seconds")]
                if not all(np.isfinite(row[key]) and row[key] >= 0 for row in rows for key in timing_names):
                    raise RuntimeError("Invalid benchmark timing")
                with h5py.File(output) as h:
                    np.testing.assert_array_equal(h["trajectory/time"][:], np.arange(args.repeats))
                    if energy:
                        arrays = [h[f"trajectory/sc_energy_{name}_J"][:] for name in ("kinetic", "pair", "induced")]
                        assert all(a.shape == (args.repeats,) and np.all(np.isfinite(a)) for a in arrays)
                        np.testing.assert_array_equal(arrays[0], np.zeros(args.repeats))
                        assert np.all(arrays[1] > 0) and np.all(arrays[2] < 0)
                        np.testing.assert_array_equal(h["trajectory/sc_energy_active_particles"][:], np.full(args.repeats, count))
                        np.testing.assert_allclose(h["trajectory/kinetic_plus_sc_energy_J"][:], sum(arrays), rtol=1e-14, atol=0)
                    else:
                        assert "sc_energy_pair_J" not in h["trajectory"]
                results.append({
                    "mesh": mesh, "ions": count, "energy_enabled": energy,
                    "mesh_nodes": rows[0]["mesh_nodes"], "mesh_tets": rows[0]["mesh_tets"],
                    "peak_rss_kib": int(stem.with_suffix(".rss-kib").read_text().strip()),
                    "median": {key: statistics.median(row[key] for row in rows) for key in timing_names},
                    "range": {key: [min(row[key] for row in rows), max(row[key] for row in rows)] for key in timing_names},
                })
            # Reuse the comparison contract (mesh signature, finite fields,
            # matching stages) with zero tolerance rather than duplicating it.
            run([sys.executable, root / "tools/benchmark_fem_reaction_compare.py", *outputs,
                 "--rtol", "0", "--atol", "0"], directory / f"n{count}-comparison.json")
            with h5py.File(outputs[0]) as a, h5py.File(outputs[1]) as b:
                for name in ("positions", "velocities", "time"):
                    assert np.all(np.isfinite(a[f"trajectory/{name}"][:]))
                    np.testing.assert_array_equal(a[f"trajectory/{name}"][:], b[f"trajectory/{name}"][:])
            print(f"verified {mesh} N={count}: energy off/on field and state parity", flush=True)
    trajectories = []
    if args.icarion:
        directory = destination / "coarse"
        for count in (1000, 10000):
            for method in ("RK4", "RK45"):
                paired_outputs = {}
                for energy in (False, True):
                    wall, rss, frames = [], [], []
                    for repeat in range(args.repeats):
                        stem = directory / f"runtime-{method}-n{count}-energy{int(energy)}-r{repeat}"
                        config = json.loads((root / "examples/fieldsolver/fem_reaction/simulation.json").read_text())
                        config.pop("fieldsolver_preprocessing")
                        config["species_database"] = str(root / "data/species_database_v1.json")
                        config["simulation"].update(integrator=method, total_time_s=4e-9, dt_s=1e-9, write_interval=1)
                        config["physics"]["space_charge_relative_tolerance"] = 1e-8
                        config["output"].update(folder=".", trajectory_file=stem.with_suffix(".h5").name,
                                                 space_charge_energy=energy)
                        species = config["ions"]["species"][0]
                        species.update(count=count, position={"type": "uniform_box", "min": [0.4]*3, "max": [0.6]*3},
                                       velocity={"type": "fixed", "value": [0.0, 0.0, 0.0]})
                        config["domains"][0]["geometry"]["radius_m"] = 0.2
                        config["domains"][0]["fields"]["field_array_terms"][0]["file"] = "field.h5"
                        write(stem.with_suffix(".json"), config)
                        start = time.perf_counter()
                        run(["/usr/bin/time", "-f", "%M", "-o", stem.with_suffix(".rss-kib"),
                             args.icarion.resolve(), stem.with_suffix(".json")], stem.with_suffix(".log"))
                        wall.append(time.perf_counter()-start)
                        rss.append(int(stem.with_suffix(".rss-kib").read_text().strip()))
                        with h5py.File(stem.with_suffix(".h5")) as h:
                            times = h["trajectory/time"][:]
                            assert np.all(np.diff(times) > 0)
                            np.testing.assert_allclose(times[-1], 4e-9, rtol=1e-12, atol=0)
                            assert np.all(np.isfinite(h["trajectory/positions"][:]))
                            assert np.all(np.isfinite(h["trajectory/velocities"][:]))
                            assert np.all(h["ions/death_time_s"][:] < 0)
                            frames.append(len(times))
                            if energy:
                                np.testing.assert_array_equal(h["trajectory/sc_energy_active_particles"][:], np.full(len(times), count))
                                with h5py.File(paired_outputs[repeat]) as baseline:
                                    for name in ("time", "positions", "velocities"):
                                        np.testing.assert_array_equal(h[f"trajectory/{name}"][:], baseline[f"trajectory/{name}"][:])
                            else:
                                paired_outputs[repeat] = stem.with_suffix(".h5")
                    trajectories.append({"ions": count, "method": method, "energy_enabled": energy,
                                         "wall_seconds": wall, "median_wall_seconds": statistics.median(wall),
                                         "peak_rss_kib": rss, "saved_frames": frames})
                    print(f"verified runtime {method} N={count} energy={energy}", flush=True)
    write(destination / "summary.json", {"status": "PASS", "results": results, "trajectories": trajectories})


if __name__ == "__main__":
    main()
