# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Check the CLI collision-counter contract with progress disabled."""

import argparse
import json
import re
import subprocess
import tempfile
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", type=Path, required=True)
    parser.add_argument("--icarion", type=Path, required=True)
    args = parser.parse_args()
    counts = []
    with tempfile.TemporaryDirectory(prefix="icarion collision result ") as directory:
        folder = Path(directory)
        for enabled in (False, True):
            config = {
                "simulation": {"total_time_s": 2e-8, "dt_s": 1e-9, "write_interval": 1,
                               "integrator": "RK4", "enable_gpu": False, "rng_seed": 42},
                "physics": {"collision_model": "HSS", "collision_multi_event_mode": enabled,
                            "collision_max_events_per_step": 4},
                "species_database": str(args.repo_root / "data/species_database_v1.json"),
                "output": {"folder": str(folder), "trajectory_file": f"{enabled}.h5",
                           "print_progress": False},
                "ions": {"species": [{"id": "H3O+", "count": 8,
                    "position": {"type": "point", "center": [0., 0., .01]},
                    "velocity": {"type": "thermal", "temperature_K": 300.}}]},
                "domains": [{"name": "contract", "instrument": "IMS",
                    "geometry": {"radius_m": .01, "length_m": .1},
                    "env": {"temperature_K": 300., "pressure_Pa": 1000., "gas_species": "He"},
                    "fields": {}}]}
            path = folder / f"{enabled}.json"
            path.write_text(json.dumps(config))
            run = subprocess.run([str(args.icarion), str(path), "--threads", "1"],
                                 cwd=folder, capture_output=True, text=True, check=True)
            lines = [line for line in run.stdout.splitlines() if line.startswith("ICARION_RESULT ")]
            assert len(lines) == 1, run.stdout + run.stderr
            result = dict(token.split("=", 1) for token in lines[0].split()[1:])
            assert result["collision_multi_event_mode"] == str(enabled).lower()
            assert result["collision_monitor_complete"] == "true"
            # Compare machine-readable counters to the engine's existing summary.
            summary = re.search(r"\(events=(\d+), ion_steps=(\d+), substeps=(\d+)\)", run.stdout)
            assert summary, run.stdout
            assert int(result["collision_events"]) == int(summary[1])
            assert int(result["collision_substeps"]) == int(summary[3]) > 0
            counts.append(int(result["collision_substeps"]))
        assert counts[1] == 4 * counts[0]


if __name__ == "__main__":
    main()
