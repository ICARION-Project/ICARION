#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Friction+OU physical gate and explicit unsupported OU rejection contracts.

The existing cold-start Friction case and +/-20% temperature bound are unchanged.
HSD/HardSphere/Langevin and stochastic+OU are negative configuration contracts.
Historical two-positive suite failures are not reclassified by this runner.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from execution_evidence import case_counts, case_evidence, negative_case_evidence, run_recorded

COMMON_DIR = Path(__file__).resolve().parents[1] / "common"
if str(COMMON_DIR) not in sys.path:
    sys.path.append(str(COMMON_DIR))
from hdf5_utils import load_species_ids  # noqa: E402

# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
T_GAS_K = 300.0
P_PA = 100.0
ION_SPECIES = "H3O+"
ION_MASS_AMU = 19.02
N_IONS = 500
DT_S = 1e-8
TOTAL_TIME_S = 5e-6
WRITE_INTERVAL = 50
RNG_SEED = 42
TOLERANCE_PCT = 20.0  # documented tolerance

MODELS = [
    {"label": "Friction+OU", "collision_model": "Friction", "enable_ou_thermalization": True},
]
REJECTION_MODELS = ["HSD", "HardSphere", "Langevin", "HSS", "GR-HSS", "InteractionPotentialModel"]


def expected_rejection(code, output):
    """A nonzero process alone is not a successful negative contract."""
    return (type(code) is int and code > 0 and code not in (124, 127) and any(message in output for message in (
        "HSD/Langevin relaxation law", "OU requires Friction",
        "enable_ou_thermalization cannot be true when using stochastic collision models",
        "Production OU is supported only with mobility-based Friction")))


def aggregate_contracts(rows):
    expected = {"Friction+OU", *[m + "+OU" for m in REJECTION_MODELS]}
    if len(rows) != len(expected) or {r["label"] for r in rows} != expected:
        return "INCOMPLETE"
    return "PASS" if all(r["status"] in ("PHYSICAL_VALIDATION_PASS", "EXPECTED_REJECTION")
                         for r in rows) else "FAIL"

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[3]
ICARION_BIN = Path(os.environ.get("ICARION_BIN", PROJECT_ROOT / "build" / "src" / "icarion_main"))
SPECIES_DB = PROJECT_ROOT / "data" / "species_database_v1.json"

from time import time_ns

_RUN_DIR = os.environ.get("ICARION_VALIDATION_RUN_DIR", str(PROJECT_ROOT / "validation/runs" / f"ou-{time_ns()}"))
if _RUN_DIR:
    RESULTS_DIR = Path(_RUN_DIR) / "results" / "ou_comparison"
else:
    RESULTS_DIR = PROJECT_ROOT / "validation" / "results" / "ou_thermalization_comparison"


# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
K_B = 1.380649e-23
AMU_TO_KG = 1.66053906660e-27


def _build_config(model_cfg: dict, h5_name: str) -> dict:
    return {
        "simulation": {
            "total_time_s": TOTAL_TIME_S,
            "dt_s": DT_S,
            "write_interval": WRITE_INTERVAL,
            "integrator": "RK4",
            "enable_gpu": False,
            "enable_openmp": True,
            "rng_seed": RNG_SEED,
        },
        "physics": {
            "collision_model": model_cfg["collision_model"],
            "enable_ou_thermalization": model_cfg["enable_ou_thermalization"],
            "enable_space_charge": False,
            "enable_reactions": False,
        },
        "species_database": str(SPECIES_DB),
        "output": {
            "folder": str(RESULTS_DIR),
            "trajectory_file": h5_name,
            "print_progress": False,
        },
        "ions": {
            "species": [
                {
                    "species_id": ION_SPECIES,
                    "count": N_IONS,
                    "position": {
                        "type": "gaussian",
                        "center": [0.0, 0.0, 0.0],
                        "std": [0.001, 0.001, 0.001],
                    },
                    "velocity": {"type": "thermal", "temperature_K": 0.1},
                }
            ]
        },
        "domains": [
            {
                "name": "thermalization_chamber",
                "instrument": "IMS",
                "geometry": {
                    "origin_m": [0.0, 0.0, -5.0],
                    "radius_m": 10,
                    "length_m": 10,
                },
                "environment": {
                    "pressure_Pa": P_PA,
                    "temperature_K": T_GAS_K,
                    "gas_species": "He",
                },
                "fields": {},
            }
        ],
    }


def _analyze(h5_path: Path) -> dict:
    with h5py.File(h5_path, "r") as f:
        velocities = f["trajectory/velocities"][:]  # (frames, ions, 3)
        times = f["trajectory/time"][:]
        species_ids = load_species_ids(f)
        if species_ids.ndim == 1:
            species_ids = species_ids[np.newaxis, :]

    n_frames, n_ions, _ = velocities.shape
    T_ions = np.zeros(n_frames)

    for i in range(n_frames):
        active = np.array([s != "" for s in species_ids[i]])
        if active.sum() > 0:
            v2 = np.sum(velocities[i, active] ** 2, axis=1)
            T_ions[i] = ION_MASS_AMU * AMU_TO_KG * v2.mean() / (3.0 * K_B)

    final_start = int(0.9 * n_frames)
    T_final = float(np.mean(T_ions[final_start:]))
    T_std = float(np.std(T_ions[final_start:]))
    error_pct = abs(T_final - T_GAS_K) / T_GAS_K * 100.0
    return {"T_final": T_final, "T_std": T_std, "error_pct": error_pct, "T_ions": T_ions, "times": times}


def main() -> int:
    if not ICARION_BIN.is_file() or not os.access(ICARION_BIN, os.X_OK):
        print(f"ERROR: ICARION binary not found: {ICARION_BIN}", file=sys.stderr)
        return 1
    RESULTS_DIR.mkdir(parents=True, exist_ok=False)
    results = []
    evidence = []
    for model in [*MODELS, *[dict(label=m + "+OU", collision_model=m,
                                enable_ou_thermalization=True) for m in REJECTION_MODELS]]:
        negative = model["collision_model"] in REJECTION_MODELS
        stem = "ou_comparison_" + model["label"].replace("+", "_plus_")
        h5_path = RESULTS_DIR / (stem + ".h5")
        cfg_path = RESULTS_DIR / (stem + ".json")
        cfg_path.write_text(json.dumps(_build_config(model, h5_path.name), indent=2))
        command = [str(ICARION_BIN), str(cfg_path)] + (["--dry-run"] if negative else [])
        code, _, output = run_recorded(command, cwd=PROJECT_ROOT,
                                      log_path=RESULTS_DIR / (stem + ".log"), timeout=300)
        row = dict(label=model["label"], contract="negative" if negative else "physical",
                   returncode=code, status="RUNTIME_FAILURE", physical_status="NOT_APPLICABLE"
                   if negative else "PHYSICAL_VALIDATION_FAIL")
        if negative:
            if expected_rejection(code, output) and not h5_path.exists():
                row["status"] = "EXPECTED_REJECTION"
        elif code == 0:
            try:
                analysis = _analyze(h5_path)
                if not np.isfinite([analysis["T_final"], analysis["T_std"], analysis["error_pct"]]).all():
                    raise ValueError("Nonfinite required OU observable")
                ok = analysis["error_pct"] <= TOLERANCE_PCT
                row.update(status="PHYSICAL_VALIDATION_PASS" if ok else "PHYSICAL_VALIDATION_FAIL",
                           physical_status="PHYSICAL_VALIDATION_PASS" if ok else "PHYSICAL_VALIDATION_FAIL",
                           T_final_K=analysis["T_final"], T_std_K=analysis["T_std"],
                           error_pct=analysis["error_pct"], tolerance_pct=TOLERANCE_PCT)
            except (OSError, ValueError, KeyError) as error:
                row.update(status="ANALYSIS_FAILURE", error=str(error))
        results.append(row)
        log_path = RESULTS_DIR / (stem + ".log")
        if negative:
            evidence.append(negative_case_evidence(model["label"], log_path, h5_path,
                                                  expected_rejection(code, output)))
        else:
            evidence.append(case_evidence(model["label"], log_path, h5_path, "T_final_K" in row,
                                          row["status"] == "PHYSICAL_VALIDATION_PASS"))
    status = aggregate_contracts(results)
    report = dict(**case_counts(evidence), policy="approved-D2-v1", status=status,
                  physical_passes=sum(r["status"] == "PHYSICAL_VALIDATION_PASS" for r in results),
                  contract_results=results,
                  historical_two_positive_result="Preserved separately; not reclassified")
    for name in ["summary.json", "ou_comparison_summary.json"]:
        with (RESULTS_DIR / name).open("x") as stream:
            json.dump(report, stream, indent=2, allow_nan=False)
    (RESULTS_DIR / "ou_comparison_report.md").write_text(
        "# Friction/local OU and unsupported configuration contracts\n\n"
        "Friction retains the original +/-20% temperature criterion. Expected rejection is not "
        "physical validation. HSD/Langevin relaxation laws remain unestablished.\n\n"
        + "\n".join(f"- {r['label']}: {r['status']}" for r in results) + "\n")
    print(json.dumps(report, indent=2))
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
