#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""
ICARION Physics Validation: Gas Mixture Mobility (Blanc's Law)

Tests HSS/EHSS collision models for gas mixtures using Blanc's Law:
    1/K_mix = Σ(x_i / K_i)

Where:
- K_mix: Mobility in gas mixture
- x_i: Mole fraction of gas component i
- K_i: Mobility in pure gas i

Test Species: H3O+ in He/N2 mixtures
Conditions: P=1000 Pa, T=300 K, E=1000 V/m (E/N ~4.1 Td, within linear regime)
"""

import argparse
import hashlib
import json
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

# Shared HDF5 helpers (species IDs)
COMMON_DIR = Path(__file__).resolve().parents[1] / "common"
if str(COMMON_DIR) not in sys.path:
    sys.path.append(str(COMMON_DIR))
from hdf5_utils import load_species_ids  # noqa: E402

# ============================================================================
# CONFIGURATION
# ============================================================================

# Reference mobilities for H3O+ (K0 at Tref=273K, P0=101325Pa)
# Source: Literature values for H3O+ in He and N2
K0_He = 24.1e-4  # m²/(V·s) - H3O+ in pure He
K0_N2 = 3.2e-4   # m²/(V·s) - H3O+ in pure N2

# Test conditions (use low-field regime so K₀ references apply directly)
P_Pa = 1000.0
T_K = 300.0
E_Vm = 1000.0  # E/N ≈ 4.1 Td -> minimal field heating
N_ions = 500  # Fewer ions for faster tests
total_time_ms = 0.1  # Shorter simulation time

# Ion species
ion_species = "H3O+"
ion_mass_amu = 19.0

# Mole fractions to test: He/N2 ratios
test_mixtures = [
    {"name": "100He_0N2",   "He": 1.00, "N2": 0.00},
    {"name": "75He_25N2",   "He": 0.75, "N2": 0.25},
    {"name": "50He_50N2",   "He": 0.50, "N2": 0.50},
    {"name": "25He_75N2",   "He": 0.25, "N2": 0.75},
    {"name": "0He_100N2",   "He": 0.00, "N2": 1.00},
]

# Physical constants
k_B = 1.380649e-23  # J/K
e = 1.602176634e-19  # C
N_A = 6.02214076e23  # 1/mol
T_ref = 273.15  # K
P_ref = 101325.0  # Pa

# Paths
PROJECT_ROOT = Path(__file__).resolve().parents[3]
ICARION_BIN = Path(os.environ.get("ICARION_BIN", PROJECT_ROOT / "build" / "src" / "icarion_main"))
RUN_DIR = os.environ.get("ICARION_VALIDATION_RUN_DIR")
if RUN_DIR:
    RUN_DIR = Path(RUN_DIR)
    RESULTS_DIR = RUN_DIR / "results" / "gas_mixture_mobility"
    FIGURES_DIR = RUN_DIR / "figures" / "physics"
    LOGS_DIR = RUN_DIR / "logs"
else:
    RESULTS_DIR = PROJECT_ROOT / "validation" / "results" / "gas_mixture_mobility"
    FIGURES_DIR = PROJECT_ROOT / "validation" / "figures" / "physics"
    LOGS_DIR = PROJECT_ROOT / "validation" / "logs"

LOG_FILE = LOGS_DIR / "GAS_MIXTURE_MOBILITY_VALIDATION.txt"

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

def log(msg, file=None):
    """Print and log message"""
    print(msg)
    if file:
        file.write(msg + "\n")
        file.flush()

def blancs_law(K0_He, K0_N2, x_He, x_N2, T_K, T_ref, P_Pa, P_ref):
    """
    Calculate mobility in gas mixture using Blanc's Law
    
    Returns K_mix at (T_K, P_Pa) in m²/(V·s)
    """
    # Convert K0 to actual K at test conditions
    K_He = K0_He * (T_K / T_ref) * (P_ref / P_Pa)
    K_N2 = K0_N2 * (T_K / T_ref) * (P_ref / P_Pa)
    
    # Blanc's Law: 1/K_mix = Σ(x_i / K_i)
    if x_He > 0 and x_N2 > 0:
        K_mix_inv = x_He / K_He + x_N2 / K_N2
        K_mix = 1.0 / K_mix_inv
    elif x_He == 1.0:
        K_mix = K_He
    elif x_N2 == 1.0:
        K_mix = K_N2
    else:
        raise ValueError("Mole fractions must sum to 1.0")
    
    return K_mix

def create_config(mixture_name, x_He, x_N2, output_file):
    """Create simulation config for gas mixture test"""
    
    # Domain size: large enough to avoid boundary effects
    length_m = 0.2  # 20 cm drift length
    radius_m = 0.1  # 10 cm radius
    
    # Electric field setup
    axial_V = E_Vm * length_m  # Voltage to achieve E_Vm field
    
    # Build gas_mixture array (only include gases with x > 0)
    gas_mixture = []
    if x_He > 0:
        gas_mixture.append({
            "species": "He",
            "mole_fraction": x_He
        })
    if x_N2 > 0:
        gas_mixture.append({
            "species": "N2",
            "mole_fraction": x_N2
        })
    
    config = {
        "simulation": {
            "total_time_s": total_time_ms * 1e-3,
            "dt_s": 1e-9,
            "write_interval": 10,
            "integrator": "RK4",
            "enable_gpu": False,  # Multi-gas mixtures only supported on CPU
            "enable_openmp": True,
            "rng_seed": 42
        },
        "physics": {
            "collision_model": "HSS",
            "enable_space_charge": False
        },
        "output": {
            "folder": str(RESULTS_DIR),
            "trajectory_file": f"drift_{mixture_name}.h5",
            "print_progress": True
        },
        "ions": {
            "species": [
                {
                    "id": ion_species,
                    "count": N_ions,
                    "position": {
                        "type": "gaussian",
                        "center": [0.0, 0.0, 0.01],
                        "std": [0.001, 0.001, 0.001]
                    },
                    "velocity": {
                        "type": "thermal",
                        "temperature_K": T_K
                    }
                }
            ]
        },
        "species_database": str(PROJECT_ROOT / "data" / "species_database_v1.json"),
        "domains": [
            {
                "name": f"mixture_test_{mixture_name}",
                "instrument": "IMS",
                "geometry": {
                    "origin_m": [0.0, 0.0, 0.0],
                    "length_m": length_m,
                    "radius_m": radius_m
                },
                "env": {
                    "temperature_K": T_K,
                    "pressure_Pa": P_Pa,
                    "gas_species": gas_mixture[0]["species"],
                    "gas_mixture": gas_mixture,
                    "gas_velocity_m_s": [0.0, 0.0, 0.0]
                },
                "fields": {
                    "DC": {
                        "axial_V": axial_V
                    }
                }
            }
        ]
    }
    
    with open(output_file, 'w') as f:
        json.dump(config, f, indent=2)
    
    return output_file

def analyze_drift_velocity(h5_file, mixture_name, logf):
    """Analyze drift velocity from simulation output"""
    
    log(f"\n📊 Analyzing: {h5_file.name}", logf)
    
    with h5py.File(h5_file, 'r') as f:
        positions = f['trajectory/positions'][:]  # (n_frames, n_ions, 3)
        times = f['trajectory/time'][:]  # (n_frames,)
        species_ids = load_species_ids(f)  # (n_frames, n_ions) - string labels
        if species_ids.ndim == 1:
            species_ids = np.broadcast_to(species_ids, positions.shape[:2])
        if (positions.ndim != 3 or positions.shape[2] != 3 or len(times) < 3
                or positions.shape[0] != len(times) or species_ids.shape != positions.shape[:2]
                or not np.all(np.isfinite(times)) or not np.all(np.isfinite(positions))
                or not np.all(np.diff(times) > 0)):
            raise ValueError("invalid, incomplete or nonfinite trajectory")
        
        # Filter: only active ions (species_id != b'')
        n_frames, n_ions, _ = positions.shape
        z_positions = positions[:, :, 2]  # Axial (z) positions
        
        # Get active ions mask (last frame) - active = has non-empty species ID
        active_mask = np.array([s not in (b'', '') for s in species_ids[-1, :]])
        n_active = np.sum(active_mask)
        
        log(f"  Ions: {n_active}/{n_ions} active", logf)
        
        if n_active < 10:
            log(f"  ❌ Too few active ions!", logf)
            return None
        
        # Calculate mean z-position vs time (only active ions)
        z_mean = np.zeros(n_frames)
        for i in range(n_frames):
            active_now = np.array([s not in (b'', '') for s in species_ids[i, :]])
            if np.sum(active_now) > 0:
                z_mean[i] = np.mean(z_positions[i, active_now])
            else:
                raise ValueError("trajectory frame contains no active species samples")
        
        # Linear fit: z = v_drift * t + z0
        # Use last 80% of trajectory for steady-state drift
        start_idx = int(0.2 * n_frames)
        slope, intercept, r_value, p_value, std_err = stats.linregress(
            times[start_idx:], z_mean[start_idx:]
        )
        
        v_drift_fit = slope
        
        # Instantaneous velocity (less reliable, for comparison)
        dz = np.diff(z_mean)
        dt = np.diff(times)
        v_instant = dz / dt
        v_drift_instant = np.mean(v_instant[start_idx:])
        v_drift_instant_std = np.std(v_instant[start_idx:])
        
        log(f"  Drift velocity (fit):      {v_drift_fit:8.1f} m/s  ← PRIMARY", logf)
        log(f"  Drift velocity (instant):  {v_drift_instant:8.1f} ± {v_drift_instant_std:6.1f} m/s  (noisy)", logf)
        log(f"  R² (fit quality):          {r_value**2:.4f}", logf)
        
        return {
            'v_drift_fit': v_drift_fit,
            'v_drift_instant': v_drift_instant,
            'v_drift_instant_std': v_drift_instant_std,
            'r_squared': r_value**2,
            'n_active': n_active,
            'times': times,
            'z_mean': z_mean,
            'mixture_name': mixture_name
        }

def run_simulation(config_file, logf):
    """Run ICARION simulation"""
    cmd = [str(ICARION_BIN), str(config_file)]
    log(f"  ✓ Running: {' '.join(cmd)}", logf)
    
    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        cwd=PROJECT_ROOT
    )
    config_file.with_suffix(".stdout.log").write_text(result.stdout)
    config_file.with_suffix(".stderr.log").write_text(result.stderr)
    config_file.with_suffix(".process.json").write_text(json.dumps({
        "command": cmd, "returncode": result.returncode,
        "config_sha256": hashlib.sha256(config_file.read_bytes()).hexdigest(),
        "executable_sha256": hashlib.sha256(ICARION_BIN.read_bytes()).hexdigest(),
    }, indent=2))
    
    if result.returncode != 0:
        log(f"  ❌ Simulation failed!", logf)
        log(f"  STDERR: {result.stderr}", logf)
        return False
    
    log(f"  ✓ Simulation complete", logf)
    return True

def create_validation_plot(results, output_file):
    """Create validation plot comparing measured vs predicted mobility"""
    
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    
    # Extract data
    x_He_list = [r['x_He'] for r in results]
    K_expected = [r['K_expected'] for r in results]
    K_measured = [r['K_measured'] for r in results]
    v_expected = [r['v_expected'] for r in results]
    v_measured = [r['v_measured'] for r in results]
    errors = [r['error_pct'] for r in results]
    mixture_names = [r['mixture_name'] for r in results]
    
    # Plot 1: Mobility vs He fraction
    ax = axes[0, 0]
    ax.plot(x_He_list, np.array(K_expected)*1e4, 'o-', label="Blanc's Law", 
            color='blue', linewidth=2, markersize=8)
    ax.plot(x_He_list, np.array(K_measured)*1e4, 's--', label="HSS (measured)", 
            color='red', linewidth=2, markersize=8)
    ax.set_xlabel("He Mole Fraction", fontsize=12)
    ax.set_ylabel("Mobility K [cm²/(V·s)]", fontsize=12)
    ax.set_title("Mobility vs Gas Mixture Composition", fontsize=13, fontweight='bold')
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)
    
    # Plot 2: Drift velocity vs He fraction
    ax = axes[0, 1]
    ax.plot(x_He_list, v_expected, 'o-', label="Expected (K·E)", 
            color='blue', linewidth=2, markersize=8)
    ax.plot(x_He_list, v_measured, 's--', label="Measured", 
            color='red', linewidth=2, markersize=8)
    ax.set_xlabel("He Mole Fraction", fontsize=12)
    ax.set_ylabel("Drift Velocity [m/s]", fontsize=12)
    ax.set_title(f"Drift Velocity (E={E_Vm} V/m, P={P_Pa} Pa)", fontsize=13, fontweight='bold')
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)
    
    # Plot 3: Error bar chart
    ax = axes[1, 0]
    colors = ['green' if abs(e) < 10 else 'orange' if abs(e) < 20 else 'red' 
              for e in errors]
    bars = ax.bar(range(len(errors)), errors, color=colors, alpha=0.7, edgecolor='black')
    ax.axhline(y=10, color='orange', linestyle='--', label='10% threshold')
    ax.axhline(y=-10, color='orange', linestyle='--')
    ax.axhline(y=0, color='black', linestyle='-', linewidth=0.5)
    ax.set_xticks(range(len(errors)))
    ax.set_xticklabels([m.replace('_', '\n') for m in mixture_names], fontsize=10)
    ax.set_ylabel("Error [%]", fontsize=12)
    ax.set_title("Relative Error per Mixture", fontsize=13, fontweight='bold')
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3, axis='y')
    
    # Plot 4: Measured vs Expected (parity plot)
    ax = axes[1, 1]
    ax.plot(v_expected, v_measured, 'o', markersize=10, color='blue')
    for i, name in enumerate(mixture_names):
        ax.annotate(name.replace('_', '\n'), (v_expected[i], v_measured[i]), 
                   fontsize=8, ha='right', va='bottom')
    
    # Perfect agreement line
    v_min = min(min(v_expected), min(v_measured))
    v_max = max(max(v_expected), max(v_measured))
    ax.plot([v_min, v_max], [v_min, v_max], 'k--', label='Perfect agreement')
    
    # ±10% error bands
    ax.fill_between([v_min, v_max], 
                     [v_min*0.9, v_max*0.9], 
                     [v_min*1.1, v_max*1.1], 
                     color='green', alpha=0.2, label='±10% error')
    
    ax.set_xlabel("Expected Drift Velocity [m/s]", fontsize=12)
    ax.set_ylabel("Measured Drift Velocity [m/s]", fontsize=12)
    ax.set_title("Parity Plot: Measured vs Expected", fontsize=13, fontweight='bold')
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)
    ax.set_aspect('equal', adjustable='box')
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"  ✓ Saved: {output_file}")

# ============================================================================
# MAIN VALIDATION
# ============================================================================

def evaluate_results(results):
    """Require exactly the requested mixtures and the unchanged <10% drift gate."""
    expected = {mixture["name"] for mixture in test_mixtures}
    references = {mixture["name"]: blancs_law(
        K0_He, K0_N2, mixture["He"], mixture["N2"], T_K, T_ref, P_Pa, P_ref
    ) for mixture in test_mixtures}
    names = [row.get("mixture_name") for row in results]
    complete = bool(expected) and len(names) == len(expected) and set(names) == expected
    metrics = ("K_expected", "K_measured", "v_expected", "v_measured", "error_pct", "n_active")
    passing = []
    for row in results:
        valid = row.get("status") == "COMPLETED_ANALYZED"
        valid = valid and all(isinstance(row.get(key), (int, float))
                              and np.isfinite(row[key]) for key in metrics)
        if valid:
            reference = references.get(row.get("mixture_name"))
            valid = (reference is not None and row["K_expected"] == reference
                     and row["v_expected"] == reference * E_Vm and row["n_active"] > 0)
        if valid:
            path = Path(row.get("output_file", ""))
            valid = path.is_file() and row["v_expected"] != 0
            if valid:
                try:
                    with h5py.File(path, "r") as handle:
                        valid = all(key in handle for key in ("trajectory/positions", "trajectory/time"))
                        if valid:
                            positions = handle["trajectory/positions"]
                            times = handle["trajectory/time"][:]
                            valid = (positions.ndim == 3 and positions.shape[-1] == 3
                                     and positions.shape[1] > 0 and times.ndim == 1
                                     and len(times) >= 3 and positions.shape[0] == len(times)
                                     and np.isfinite(times).all() and (np.diff(times) > 0).all())
                except OSError:
                    valid = False
        if valid:
            error = (row["v_measured"] - row["v_expected"]) / row["v_expected"] * 100
            valid = (row["error_pct"] == error and abs(error) < 10
                     and row["K_measured"] == row["v_measured"] / E_Vm)
        passing.append(bool(valid))
    return {
        "expected_cases": len(expected), "reported_cases": len(results),
        "passed_cases": sum(passing), "complete": complete,
        "physical_status": ("PHYSICAL_VALIDATION_PASS" if complete and all(passing)
                            else "PHYSICAL_VALIDATION_FAIL"),
        "results": results,
    }


def main(argv=None):
    global ICARION_BIN, RESULTS_DIR, FIGURES_DIR, LOGS_DIR, LOG_FILE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--icarion-bin", type=Path, default=ICARION_BIN)
    parser.add_argument("--output-dir", type=Path,
                        help="new isolated run directory; existing directories are rejected")
    args = parser.parse_args(argv)
    ICARION_BIN = args.icarion_bin.resolve()
    if not ICARION_BIN.is_file() or not os.access(ICARION_BIN, os.X_OK):
        parser.error(f"ICARION binary is not executable: {ICARION_BIN}")
    parent = Path(os.environ.get("ICARION_VALIDATION_RUN_DIR", PROJECT_ROOT / "validation/runs"))
    output = args.output_dir or parent / ("mixture-mobility-" + datetime.now().strftime("%Y%m%d-%H%M%S-%f"))
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    RESULTS_DIR, FIGURES_DIR, LOGS_DIR = output / "results", output / "figures", output / "logs"
    for directory in (RESULTS_DIR, FIGURES_DIR, LOGS_DIR):
        directory.mkdir()
    LOG_FILE = LOGS_DIR / "GAS_MIXTURE_MOBILITY_VALIDATION.txt"
    results = []
    with LOG_FILE.open("w") as logf:
        log(f"Executable: {ICARION_BIN}", logf)
        for mixture in test_mixtures:
            name = mixture["name"]
            h5_file = RESULTS_DIR / f"drift_{name}.h5"
            row = {"mixture_name": name, "x_He": mixture["He"], "x_N2": mixture["N2"],
                   "output_file": str(h5_file), "status": "SIMULATION_FAILED"}
            results.append(row)  # Retain the requested case even if any subsequent step fails.
            try:
                config_file = RESULTS_DIR / f"config_{name}.json"
                create_config(name, mixture["He"], mixture["N2"], config_file)
                if not run_simulation(config_file, logf):
                    continue
                row["status"] = "MISSING_RESULT"
                if not h5_file.is_file():
                    continue
                row["status"] = "ANALYSIS_FAILED"
                analysis = analyze_drift_velocity(h5_file, name, logf)
                if analysis is None:
                    continue
                required = ("v_drift_fit", "v_drift_instant", "v_drift_instant_std", "r_squared", "n_active")
                if not all(np.isfinite(analysis[key]) for key in required):
                    row["status"] = "INVALID_NUMERICAL_RESULT"
                    continue
                expected = blancs_law(K0_He, K0_N2, mixture["He"], mixture["N2"], T_K, T_ref, P_Pa, P_ref)
                velocity = float(analysis["v_drift_fit"])
                row.update(K_expected=expected, K_measured=velocity / E_Vm,
                           v_expected=expected * E_Vm, v_measured=velocity,
                           error_pct=(velocity - expected * E_Vm) / (expected * E_Vm) * 100,
                           n_active=int(analysis["n_active"]), status="COMPLETED_ANALYZED")
            except Exception as exc:
                row["reason"] = str(exc)
                log(f"{name}: {row['status']}: {exc}", logf)
            finally:
                (output / "summary.json").write_text(json.dumps(evaluate_results(results), indent=2, allow_nan=False) + "\n")
        summary = evaluate_results(results)
        log(f"{summary['physical_status']}: {summary['passed_cases']}/{summary['expected_cases']}", logf)
        # Failure rows remain in the authoritative summary; plots show analyzed rows only.
        analyzed = [row for row in results if row["status"] == "COMPLETED_ANALYZED"]
        if analyzed:
            create_validation_plot(analyzed, FIGURES_DIR / "gas_mixture_mobility_validation.png")
    return 0 if summary["physical_status"] == "PHYSICAL_VALIDATION_PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
