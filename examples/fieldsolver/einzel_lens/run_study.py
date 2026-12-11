#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Run separate RZ, sampling and timestep refinements of the Einzel-lens example."""
from __future__ import annotations

import argparse
import json
import os
import subprocess
from pathlib import Path

try:
    from .analyze import analyze, load_beam, verify_initial_ensemble, write_csv
except ImportError:
    from analyze import analyze, load_beam, verify_initial_ensemble, write_csv

EXAMPLE = Path(__file__).resolve().parent
ROOT = EXAMPLE.parents[2]


def prepare_pair(directory: Path, variant: str, ions: int | None = None) -> None:
    """Derive both configs from the tutorial; keep geometry and ensemble shared."""
    directory.mkdir(parents=True, exist_ok=False)
    for name in ("reference", "lens"):
        field = json.loads((EXAMPLE / f"fieldsolver_{name}.json").read_text())
        fs = field["fieldsolver"]
        fs["geometry"]["path"] = str(EXAMPLE / "geometry.json")
        sim = json.loads((EXAMPLE / f"simulation_{name}.json").read_text())
        sim["species_database"] = str(ROOT / "data/species_database_v1.json")
        if ions is not None:
            sim["ions"]["species"][0]["count"] = ions
        if variant == "rz_refined":
            fs["numerics"]["grid"] = {"r_nodes": 121, "z_nodes": 361}
        elif variant == "sampling_refined":
            fs["outputs"][0]["grid"].update(nx=81, ny=81, nz=361)
        elif variant == "timestep_refined":
            sim["simulation"]["dt_s"] *= .5
        elif variant == "voltage_50":
            for boundary in fs["boundaries"]:
                if boundary["target"] == "center_lens" and name == "lens":
                    boundary["potential_V"] = 50.0
        elif variant == "voltage_125":
            for boundary in fs["boundaries"]:
                if boundary["target"] == "center_lens" and name == "lens":
                    boundary["potential_V"] = 125.0
        elif variant != "baseline":
            raise ValueError(f"Unknown variant {variant}")
        # Generated configs live beside each variant's outputs. Source examples stay untouched.
        for output in fs["outputs"]:
            output["path"] = str(Path(output["path"]).relative_to("results"))
        sim["output"]["folder"] = name
        sim["domains"][0]["fields"]["field_array_terms"][0]["file"] = f"{name}/field.h5"
        for filename, config in ((f"fieldsolver_{name}.json", field), (f"simulation_{name}.json", sim)):
            (directory / filename).write_text(json.dumps(config, indent=2) + "\n")


def run_pair(directory: Path, binary: Path, dry_run: bool = True) -> None:
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for name in ("reference", "lens"):
        command = [str(binary.resolve()), str(directory / f"simulation_{name}.json")]
        for extra, suffix in ((["--dry-run"], "dry-run"), ([], "run")) if dry_run else (([], "run"),):
            result = subprocess.run(command + extra, cwd=ROOT, env=env, capture_output=True,
                                    text=True, encoding="utf-8", errors="replace", timeout=180)
            (directory / f"{name}-{suffix}.log").write_text(result.stdout + result.stderr)
            if result.returncode:
                raise RuntimeError(f"{name} failed; see {directory / f'{name}-{suffix}.log'}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--icarion", type=Path, required=True,
                        help="CPU icarion_main executable; fieldsolver must be beside it")
    parser.add_argument("--output-dir", type=Path, default=EXAMPLE / "results/study")
    parser.add_argument("--voltages", action="store_true", help="Also evaluate 50 and 125 V")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    if output.exists():
        parser.error("Output directory already exists; choose a new --output-dir to preserve results")
    output.mkdir(parents=True)
    reports, rows = {}, []
    baseline = None
    variants = ["baseline", "rz_refined", "sampling_refined", "timestep_refined"]
    if args.voltages:
        variants += ["voltage_50", "voltage_125"]
    for variant in variants:
        directory = output / variant
        prepare_pair(directory, variant)
        run_pair(directory, args.icarion)
        reports[variant] = analyze(directory, make_figures=False)
        beam = load_beam(directory / "reference/trajectories.h5")
        if baseline is None:
            baseline = beam
        verify_initial_ensemble(baseline, beam)
        for name in ("reference", "lens"):
            m = reports[variant][name]
            rows.append([variant, name, m["crossing"], m["r90_m"],
                         m["transmission_crossing_over_injected"], m["acceptance_target_over_injected"],
                         m["max_abs_delta_K_plus_q_phi_eV"]])
        print(variant, json.dumps(reports[variant]["lens"], allow_nan=False), flush=True)
    (output / "study.json").write_text(json.dumps(reports, indent=2, allow_nan=False) + "\n")
    write_csv(output / "study.csv", ["variant", "beam", "crossing", "r90_m", "transmission",
                                     "target_acceptance", "max_abs_delta_energy_eV"], rows)


if __name__ == "__main__":
    main()
