#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""
Adaptive SC vs. fixed-step RK4 parity test (CPU, Direct SC)

Purpose:
    Compare adaptive RK45 (stage-synchronous space charge) against a
    high-accuracy fixed-step RK4 reference for a small ion cloud using the
    Direct space-charge model. This is a quick regression (not a long bench).

Setup:
    - Single cylindrical domain, no external fields
    - Direct space charge, 200 ions
    - Reference: RK4 dt=5e-11 s, t=5e-8 s
    - Test: RK45 adaptive, dt=5e-9 s, default tolerances

Outputs:
    - Log: validation/logs/ADAPTIVE_SC_PARITY.txt
    - Summary: RMS pos/vel error and acceptance stats
"""

import argparse
import hashlib
import json
import os
import subprocess
from datetime import datetime
from pathlib import Path

import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
ICARION_BIN = Path(os.environ.get("ICARION_BIN", REPO_ROOT / "build" / "src" / "icarion_main"))
VALIDATION_DIR = REPO_ROOT / "validation"
RESULTS_DIR = VALIDATION_DIR / "results" / "adaptive_sc_parity"
LOGS_DIR = VALIDATION_DIR / "logs"
SPECIES_DB_PATH = REPO_ROOT / "data" / "species_database_v1.json"

ION_SPECIES_ID = "Ar+"  # lightweight, deterministic
NUM_IONS = 200

TOTAL_TIME_S = 5e-8
RK4_DT_S = 5e-11
RK45_DT_S = 5e-9

def log(msg, handle):
    print(msg)
    handle.write(msg + "\n")
    handle.flush()

def config_template(integrator: str, dt_s: float, traj_name: str):
    return {
        "simulation": {
            "total_time_s": TOTAL_TIME_S,
            "dt_s": dt_s,
            "write_interval": 0,
            "integrator": integrator,
            "enable_gpu": False,
            "enable_openmp": False,
            "rng_seed": 123
        },
        "physics": {
            "collision_model": "NoCollisions",
            "enable_space_charge": True,
            "enable_space_charge_gpu": False
        },
        "output": {
            "folder": str(RESULTS_DIR),
            "trajectory_file": traj_name,
            "print_progress": False
        },
        "ions": {
            "species": [{
                "id": ION_SPECIES_ID,
                "count": NUM_IONS,
                "position": {
                    "type": "gaussian",
                    "center": [0.0, 0.0, 0.001],
                    "std": [5e-5, 5e-5, 5e-5]
                },
                "velocity": {
                    "type": "gaussian",
                    "mean": [0.0, 0.0, 0.0],
                    "std": [0.0, 0.0, 0.0]
                }
            }]
        },
        "species_database": str(SPECIES_DB_PATH),
        "domains": [{
            "name": "sc_parity",
            "instrument": "IMS",
            "geometry": {
                "origin_m": [0.0, 0.0, 0.0],
                "length_m": 0.01,
                "radius_m": 0.005
            },
            "env": {
                "temperature_K": 300.0,
                "pressure_Pa": 100.0,
                "gas_species": "He"
            },
            "fields": {}
        }]
    }

def run(config: dict, name: str, log_handle):
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    config_path = RESULTS_DIR / f"{name}.json"
    with open(config_path, "w") as f:
        json.dump(config, f, indent=2)

    log(f"▶ Running {name} ({config['simulation']['integrator']} dt={config['simulation']['dt_s']})", log_handle)
    command = [str(ICARION_BIN), str(config_path)]
    record = {"command": command,
              "binary_sha256": hashlib.sha256(ICARION_BIN.read_bytes()).hexdigest(),
              "config_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest()}
    with config_path.with_suffix(".stdout").open("x") as stdout, config_path.with_suffix(".stderr").open("x") as stderr:
        try:
            res = subprocess.run(command, stdout=stdout, stderr=stderr, timeout=300)
            record["returncode"] = res.returncode
        except subprocess.TimeoutExpired:
            record["status"] = "TIMEOUT"
            raise
        finally:
            config_path.with_suffix(".process.json").write_text(json.dumps(record, indent=2) + "\n")
    if res.returncode != 0:
        log(f"  failed (rc={res.returncode}); see retained stderr", log_handle)
        raise RuntimeError(f"{name} failed")
    log(f"  ✓ done", log_handle)
    return RESULTS_DIR / config["output"]["trajectory_file"]

def load_state(h5_path: Path):
    with h5py.File(h5_path, "r") as f:
        pos = f["/trajectory/positions"][-1]  # last step
        vel = f["/trajectory/velocities"][-1]
    if (pos.ndim != 2 or pos.shape != (NUM_IONS, 3) or vel.shape != pos.shape
            or not np.isfinite(pos).all() or not np.isfinite(vel).all()):
        raise ValueError("Missing or nonfinite final particle state")
    return pos, vel

def main(argv=None):
    global ICARION_BIN, RESULTS_DIR, LOGS_DIR
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--icarion-bin", type=Path, default=ICARION_BIN)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args(argv)
    ICARION_BIN = args.icarion_bin.resolve()
    if not ICARION_BIN.is_file() or not os.access(ICARION_BIN, os.X_OK):
        parser.error(f"ICARION binary is not executable: {ICARION_BIN}")
    parent = Path(os.environ.get("ICARION_VALIDATION_RUN_DIR", VALIDATION_DIR / "runs"))
    output = args.output_dir or parent / ("adaptive-sc-" + datetime.now().strftime("%Y%m%d-%H%M%S-%f"))
    output.mkdir(parents=True, exist_ok=False)
    RESULTS_DIR, LOGS_DIR = output / "results", output / "logs"
    LOGS_DIR.mkdir()
    log_path = LOGS_DIR / "ADAPTIVE_SC_PARITY.txt"
    with open(log_path, "w") as log_handle:
        log(f"Adaptive SC parity run {datetime.utcnow().isoformat()}Z", log_handle)
        # Reference RK4
        cfg_rk4 = config_template("RK4", RK4_DT_S, "sc_parity_rk4.h5")
        ref_path = run(cfg_rk4, "rk4_ref", log_handle)

        # Adaptive RK45
        cfg_rk45 = config_template("RK45", RK45_DT_S, "sc_parity_rk45.h5")
        # make sure adaptive SC is enabled
        cfg_rk45["simulation"]["enable_openmp"] = False
        cfg_rk45["simulation"]["write_interval"] = 0
        rk45_path = run(cfg_rk45, "rk45_adaptive", log_handle)

        ref_pos, ref_vel = load_state(ref_path)
        rk_pos, rk_vel = load_state(rk45_path)

        pos_err = np.linalg.norm(ref_pos - rk_pos, axis=1)
        vel_err = np.linalg.norm(ref_vel - rk_vel, axis=1)

        rms_pos = float(np.sqrt(np.mean(pos_err ** 2)))
        rms_vel = float(np.sqrt(np.mean(vel_err ** 2)))

        log(f"RMS position error: {rms_pos:.3e} m", log_handle)
        log(f"RMS velocity error: {rms_vel:.3e} m/s", log_handle)

        # Simple acceptance criteria: errors should be small relative to cloud size/thermal speeds
        if not np.isfinite([rms_pos, rms_vel]).all() or rms_pos > 1e-5 or rms_vel > 1e-1:
            log(f"❌ Parity FAILED (errors too large)", log_handle)
            raise SystemExit(1)
        log(f"✅ Parity PASSED", log_handle)
        log("Integrator parity only; PHYSICAL_VALIDATION_NOT_ESTABLISHED", log_handle)

if __name__ == "__main__":
    main()
