#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""E2E validation gate for output diagnostics features.

Covers v1.1 output-path additions with a runtime check:
- output.trajectory_mode=minimal -> /analysis/minimal_transport
- output.deep_analysis.mode=sampled_events -> /analysis/deep_collision
- reproducibility embed cap via ICARION_HDF5_MAX_EMBED_BYTES
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from dataclasses import dataclass
from pathlib import Path
from time import time_ns
from typing import Any

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from execution_evidence import case_counts, case_evidence, run_recorded

REPO_ROOT = Path(__file__).resolve().parents[3]
VALIDATION_DIR = REPO_ROOT / "validation"
SPECIES_DB = REPO_ROOT / "data" / "species_database_v1.json"
DEFAULT_BIN = Path(os.environ.get("ICARION_BIN", REPO_ROOT / "build" / "src" / "icarion_main"))

RUN_DIR_ENV = os.environ.get("ICARION_VALIDATION_RUN_DIR", str(VALIDATION_DIR / "runs" / f"output_diagnostics_e2e-{time_ns()}"))
if RUN_DIR_ENV:
    RUN_DIR = Path(RUN_DIR_ENV)
    OUT_DIR = RUN_DIR / "results" / "physics" / "output_diagnostics"
    LOG_DIR = RUN_DIR / "logs" / "output_diagnostics"
else:
    OUT_DIR = VALIDATION_DIR / "results" / "physics" / "output_diagnostics"
    LOG_DIR = VALIDATION_DIR / "logs" / "output_diagnostics"


@dataclass
class CheckResult:
    name: str
    status: str
    note: str


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Validate output diagnostics E2E")
    ap.add_argument("--icarion-bin", type=Path, default=DEFAULT_BIN)
    ap.add_argument("--species", default="H3O+")
    ap.add_argument("--gas", default="He")
    ap.add_argument("--pressure-pa", type=float, default=1200.0)
    ap.add_argument("--temperature-k", type=float, default=300.0)
    ap.add_argument("--ion-count", type=int, default=400)
    ap.add_argument("--dt-s", type=float, default=4.0e-9)
    ap.add_argument("--total-time-s", type=float, default=1.0e-5)
    ap.add_argument("--write-interval", type=int, default=20)
    ap.add_argument("--embed-cap-bytes", type=int, default=1024)
    ap.add_argument("--timeout", type=int, default=900)
    return ap.parse_args()


def build_config(
    args: argparse.Namespace, out_folder: Path, traj_name: str, traj_mode: str = "minimal"
) -> dict[str, Any]:
    return {
        "simulation": {
            "total_time_s": args.total_time_s,
            "dt_s": args.dt_s,
            "write_interval": args.write_interval,
            "integrator": "RK4",
            "enable_openmp": True,
            "enable_gpu": False,
            "rng_seed": 42,
        },
        "physics": {
            "collision_model": "HSS",
            "enable_space_charge": False,
            "enable_reactions": False,
        },
        "species_database": str(SPECIES_DB),
        "output": {
            "folder": str(out_folder),
            "trajectory_file": traj_name,
            "trajectory_mode": traj_mode,
            "print_progress": False,
            "deep_analysis": {
                "mode": "sampled_events",
                "domain_filter_index": -1,
                "sample_every_n": 5,
                "max_events_per_ion": 200,
            },
        },
        "ions": {
            "species": [
                {
                    "id": args.species,
                    "count": args.ion_count,
                    "position": {
                        "type": "gaussian",
                        "center": [0.0, 0.0, 0.0],
                        "std": [4e-5, 4e-5, 4e-5],
                    },
                    "velocity": {
                        "type": "thermal",
                        "temperature_K": args.temperature_k,
                    },
                }
            ]
        },
        "domains": [
            {
                "name": "output_diag_gate",
                "instrument": "IMS",
                "geometry": {
                    "origin_m": [0.0, 0.0, -0.02],
                    "length_m": 0.04,
                    "radius_m": 0.01,
                },
                "env": {
                    "temperature_K": args.temperature_k,
                    "pressure_Pa": args.pressure_pa,
                    "gas_species": args.gas,
                    "gas_velocity_m_s": [0.0, 0.0, 0.0],
                },
                "fields": {"DC": {"axial_V": 40.0}},
            }
        ],
    }


def run_case(
    args: argparse.Namespace,
    cfg_path: Path,
    log_path: Path,
    extra_env: dict[str, str] | None = None,
) -> tuple[int, float, str]:
    env = os.environ.copy()
    if extra_env:
        env.update(extra_env)

    return run_recorded([str(args.icarion_bin), str(cfg_path), "--threads", "1"],
                        cwd=REPO_ROOT, log_path=log_path, timeout=args.timeout, env=env)


def check_minimal_and_deep(h5_path: Path) -> list[CheckResult]:
    checks: list[CheckResult] = []

    with h5py.File(h5_path, "r") as f:
        # 1) metadata/config trajectory mode
        traj_mode = ""
        if "/metadata/config/trajectory_mode" in f:
            raw = f["/metadata/config/trajectory_mode"][()]
            if isinstance(raw, bytes):
                traj_mode = raw.decode("utf-8")
            else:
                traj_mode = str(raw)

        if traj_mode == "minimal":
            checks.append(CheckResult("trajectory_mode", "PASS", "metadata trajectory_mode=minimal"))
        else:
            checks.append(CheckResult("trajectory_mode", "FAIL", f"unexpected trajectory_mode={traj_mode!r}"))

        # 2) minimal transport group + finite arrays
        required_minimal = [
            "/analysis/minimal_transport/final_pos_x",
            "/analysis/minimal_transport/final_pos_y",
            "/analysis/minimal_transport/final_pos_z",
            "/analysis/minimal_transport/final_vel_x",
            "/analysis/minimal_transport/final_vel_y",
            "/analysis/minimal_transport/final_vel_z",
            "/analysis/minimal_transport/active",
        ]
        missing = [p for p in required_minimal if p not in f]
        if missing:
            checks.append(CheckResult("minimal_transport_presence", "FAIL", f"missing datasets: {missing}"))
        else:
            finites_ok = True
            n = None
            for p in required_minimal[:-1]:  # numeric arrays
                arr = np.asarray(f[p][:], dtype=float)
                if arr.size == 0 or not np.isfinite(arr).all():
                    finites_ok = False
                if n is None:
                    n = arr.size
                elif n != arr.size:
                    finites_ok = False
            checks.append(
                CheckResult(
                    "minimal_transport_finite",
                    "PASS" if finites_ok else "FAIL",
                    "minimal transport arrays finite and consistent" if finites_ok else "invalid or inconsistent minimal arrays",
                )
            )

        # 3) trajectory snapshots should be absent in minimal mode
        has_positions = "/trajectory/positions" in f
        checks.append(
            CheckResult(
                "trajectory_snapshots_disabled",
                "PASS" if not has_positions else "FAIL",
                "trajectory snapshots disabled in minimal mode" if not has_positions else "/trajectory/positions exists unexpectedly",
            )
        )

        # 4) deep collision summary presence
        deep_required = [
            "/analysis/deep_collision/mode",
            "/analysis/deep_collision/collisions_total",
            "/analysis/deep_collision/mean_delta_pz_kgms",
        ]
        deep_missing = [p for p in deep_required if p not in f]
        if deep_missing:
            checks.append(CheckResult("deep_collision_presence", "FAIL", f"missing deep datasets: {deep_missing}"))
        else:
            mode_raw = f["/analysis/deep_collision/mode"][()]
            mode = mode_raw.decode("utf-8") if isinstance(mode_raw, bytes) else str(mode_raw)
            collisions = np.asarray(f["/analysis/deep_collision/collisions_total"][:], dtype=np.int64)
            deep_ok = mode == "sampled_events" and collisions.size > 0
            checks.append(
                CheckResult(
                    "deep_collision_summary",
                    "PASS" if deep_ok else "FAIL",
                    f"mode={mode}, ions={collisions.size}, collisions_sum={int(collisions.sum())}",
                )
            )
            # events group is optional when no sampled events are retained
            has_events = "/analysis/deep_collision/events/time_s" in f
            checks.append(
                CheckResult(
                    "deep_collision_events",
                    "PASS" if has_events else "PARTIAL",
                    "sampled event stream present" if has_events else "events stream absent (allowed when no events retained)",
                )
            )

    return checks


def prepare_cap_config(args, out_folder: Path, trajectory: str):
    # A small inert external input exercises successful embedding alongside the large species DB.
    small_db = out_folder / "empty_reactions.json"
    with small_db.open('x', encoding='utf-8') as stream:
        stream.write('{"reactions":[]}')
    config = build_config(args, out_folder, trajectory, traj_mode="minimal")
    config['reaction_database'] = str(small_db.resolve())
    return config


def check_embed_cap(h5_path: Path, expected_cap: int) -> list[CheckResult]:
    """Check payload bytes, source identities and statuses; metadata alone is insufficient."""
    checks: list[CheckResult] = []

    def text(dataset):
        value = dataset[()]
        return value.decode("utf-8") if isinstance(value, bytes) else str(value)

    with h5py.File(h5_path, "r") as f:
        root = f["/metadata/reproducibility"]
        cap = root.get("embed_max_bytes")
        if cap is None or cap.shape != () or cap.dtype.kind not in "ui" or int(cap[()]) != expected_cap:
            return [CheckResult("embed_cap_metadata", "FAIL", "missing, noninteger or incorrect limit")]
        checks.append(CheckResult("embed_cap_value", "PASS", f"embed_max_bytes={expected_cap}"))
        blobs = root["input_blobs"]
        # Old outputs predate the opt-in policy and always requested embedding.
        setting = f.get("metadata/config/embed_field_arrays")
        if setting is not None and (setting.shape != () or setting.dtype.kind not in 'bui'
                                    or int(setting[()]) not in (0, 1)):
            return [CheckResult("embed_field_policy", "FAIL", "invalid field embedding setting")]
        embed_fields = bool(setting[()]) if setting is not None else True
        hashes = root["input_hash"]
        entries = [(name, hash_name) for name, hash_name in (
            ("config_json", "config_sha256"), ("species_db_json", "species_db_sha256"),
            ("reaction_db_json", "reaction_db_sha256"))]
        # The existing writer omits both vectors for an empty field inventory.
        field_files = hashes["field_arrays/files"].asstr()[...].reshape(-1).tolist() if 'field_arrays/files' in hashes else []
        field_hashes = hashes["field_arrays/sha256"].asstr()[...].reshape(-1).tolist() if 'field_arrays/sha256' in hashes else []
        if len(field_files) != len(field_hashes):
            return [CheckResult("embed_field_inventory", "FAIL", "field paths/hashes differ in length")]
        entries.extend((f"field_arrays/blob_{i}", None) for i in range(len(field_files)))
        allowed = {name + suffix for name, _ in entries for suffix in ("", "_filename", "_status")}
        observed = []
        blobs.visititems(lambda name, item: observed.append(name) if isinstance(item, h5py.Dataset) else None)
        checks.append(CheckResult("embed_inventory", "PASS" if set(observed) <= allowed else "FAIL",
                                  f"unexpected datasets: {sorted(set(observed) - allowed)}"))
        for name, hash_name in entries:
            try:
                status = text(blobs[name + "_status"])
                filename = text(blobs[name + "_filename"])
                source = Path(filename) if filename else None
                digest = text(hashes[hash_name]) if hash_name else field_hashes[int(name.rsplit("_", 1)[1])]
                if hash_name is None and filename != field_files[int(name.rsplit("_", 1)[1])]:
                    raise ValueError("field filename contradicts input_hash inventory")
                payload = None
                if name in blobs:
                    ds = blobs[name]
                    if name.startswith("field_arrays/"):
                        if ds.ndim != 1 or ds.dtype != np.dtype("uint8"):
                            raise ValueError("field blob must be a uint8 vector")
                        stored_size = ds.size
                    else:
                        if ds.shape != () or h5py.check_string_dtype(ds.dtype) is None:
                            raise ValueError("JSON blob must be a scalar string")
                        value = ds[()]
                        payload = value if isinstance(value, bytes) else value.encode("utf-8")
                        stored_size = len(payload)
                        if not ds.id.get_type().is_variable_str():
                            # h5py strips trailing NUL bytes; also inspect the fixed storage width.
                            terminator = int(ds.id.get_type().get_strpad() == h5py.h5t.STR_NULLTERM)
                            stored_size = max(stored_size, ds.dtype.itemsize - terminator)
                    if stored_size > expected_cap:
                        raise ValueError(f"stored {stored_size} bytes exceeds cap {expected_cap}")
                    if payload is None:
                        payload = ds[...].tobytes()
                if status != "embedded" and payload is not None:
                    raise ValueError(f"{status} contradicts a present payload")
                if source is None:
                    if status != "not_configured" or digest != "N/A":
                        raise ValueError("unconfigured input has contradictory status/hash")
                elif not source.exists():
                    if status != "missing" or digest != "N/A":
                        raise ValueError("missing input has contradictory status/hash")
                elif not source.is_file():
                    if status != "read_error" or digest != "N/A":
                        raise ValueError("unreadable input has contradictory status/hash")
                else:
                    with source.open("rb") as stream:
                        actual_hash = hashlib.file_digest(stream, "sha256").hexdigest()
                    if digest != actual_hash:
                        raise ValueError("source hash mismatch")
                    size = source.stat().st_size
                    expected = "skipped_size_limit" if size > expected_cap else "embedded"
                    if hash_name is None and not embed_fields:
                        expected = "disabled_by_config"
                    if status != expected:
                        raise ValueError(f"source has {size} bytes: expected {expected}, got {status}")
                    if status == "embedded":
                        if payload is None or len(payload) != size or hashlib.sha256(payload).hexdigest() != digest:
                            raise ValueError("embedded bytes do not match source")
                checks.append(CheckResult("embed_" + name, "PASS",
                                          f"{status}; stored_bytes={len(payload) if payload is not None else 0}"))
            except (KeyError, OSError, ValueError, TypeError) as exc:
                checks.append(CheckResult("embed_" + name, "FAIL", str(exc)))
    return checks


def compare_minimal_vs_default(
    minimal_h5: Path, default_h5: Path, tol_rel: float = 1e-10, tol_abs: float = 1e-20
) -> list[CheckResult]:
    """Compare minimal-mode and full-mode outputs with identical seed.
    
    Verifies that minimal mode stores the same physical state as full mode
    for core trajectory endpoints and statistics.
    """
    checks: list[CheckResult] = []

    with h5py.File(minimal_h5, "r") as minimal_f, h5py.File(default_h5, "r") as default_f:
        # Check if both files have the required datasets
        required_minimal = [
            "/analysis/minimal_transport/final_pos_x",
            "/analysis/minimal_transport/final_pos_y",
            "/analysis/minimal_transport/final_pos_z",
            "/analysis/minimal_transport/final_vel_x",
            "/analysis/minimal_transport/final_vel_y",
            "/analysis/minimal_transport/final_vel_z",
            "/analysis/minimal_transport/active",
        ]

        # Full mode should have trajectory snapshots
        if "/trajectory/positions" not in default_f:
            checks.append(
                CheckResult("full_mode_trajectories", "FAIL", "/trajectory/positions missing in full mode")
            )
            return checks

        # Extract final states from full mode trajectories
        default_pos = default_f["/trajectory/positions"][-1, :, :]  # last snapshot, all ions
        default_vel = default_f["/trajectory/velocities"][-1, :, :]
        
        # Determine active status: ions with death_time_s == -1 are still alive
        death_times = np.asarray(default_f["/ions/death_time_s"][:], dtype=float)
        default_active = death_times < 0  # -1 means still alive
        
        if default_pos.shape[0] == 0:
            checks.append(CheckResult("full_mode_data", "FAIL", "full mode has no trajectory data"))
            return checks

        minimal_pos_x = np.asarray(minimal_f["/analysis/minimal_transport/final_pos_x"][:], dtype=float)
        minimal_pos_y = np.asarray(minimal_f["/analysis/minimal_transport/final_pos_y"][:], dtype=float)
        minimal_pos_z = np.asarray(minimal_f["/analysis/minimal_transport/final_pos_z"][:], dtype=float)
        minimal_vel_x = np.asarray(minimal_f["/analysis/minimal_transport/final_vel_x"][:], dtype=float)
        minimal_vel_y = np.asarray(minimal_f["/analysis/minimal_transport/final_vel_y"][:], dtype=float)
        minimal_vel_z = np.asarray(minimal_f["/analysis/minimal_transport/final_vel_z"][:], dtype=float)
        minimal_active = np.asarray(minimal_f["/analysis/minimal_transport/active"][:], dtype=bool)

        # Stack minimal positions
        minimal_pos = np.column_stack([minimal_pos_x, minimal_pos_y, minimal_pos_z])

        # Check shape consistency
        if minimal_pos.shape[0] != default_pos.shape[0]:
            checks.append(
                CheckResult(
                    "data_shape_consistency",
                    "FAIL",
                    f"ion count mismatch: minimal={minimal_pos.shape[0]}, full={default_pos.shape[0]}",
                )
            )
            return checks

        checks.append(
            CheckResult(
                "data_shape_consistency",
                "PASS",
                f"both modes have {minimal_pos.shape[0]} ions",
            )
        )

        # Compare positions
        pos_diff = np.abs(minimal_pos - default_pos[:, :3])
        pos_max_rel = np.max(np.absolute(pos_diff / (np.abs(default_pos[:, :3]) + 1e-20)))
        pos_max_abs = np.max(pos_diff)

        pos_ok = pos_max_rel < tol_rel or pos_max_abs < tol_abs
        checks.append(
            CheckResult(
                "final_position_agreement",
                "PASS" if pos_ok else "FAIL",
                f"max_rel={pos_max_rel:.2e}, max_abs={pos_max_abs:.2e}m",
            )
        )

        # Compare velocities
        minimal_vel = np.column_stack([minimal_vel_x, minimal_vel_y, minimal_vel_z])
        vel_diff = np.abs(minimal_vel - default_vel[:, :3])
        vel_max_rel = np.max(np.absolute(vel_diff / (np.abs(default_vel[:, :3]) + 1e-20)))
        vel_max_abs = np.max(vel_diff)

        vel_ok = vel_max_rel < tol_rel or vel_max_abs < tol_abs
        checks.append(
            CheckResult(
                "final_velocity_agreement",
                "PASS" if vel_ok else "FAIL",
                f"max_rel={vel_max_rel:.2e}, max_abs={vel_max_abs:.2e}m/s",
            )
        )

        # Compare active status (should be identical)
        active_match = np.array_equal(minimal_active, default_active)
        checks.append(
            CheckResult(
                "active_status_agreement",
                "PASS" if active_match else "FAIL",
                f"minimal active={int(minimal_active.sum())}/{len(minimal_active)}, full active={int(default_active.sum())}/{len(default_active)}",
            )
        )

        # Summary statistics comparison
        mean_pos_diff = np.mean(np.linalg.norm(pos_diff, axis=1))
        mean_vel_diff = np.mean(np.linalg.norm(vel_diff, axis=1))
        checks.append(
            CheckResult(
                "mean_state_difference",
                "PASS" if mean_pos_diff < 1e-15 and mean_vel_diff < 1e-15 else "PARTIAL",
                f"mean position delta={mean_pos_diff:.2e}m, mean velocity delta={mean_vel_diff:.2e}m/s",
            )
        )

    return checks


def summarize_status(checks: list[CheckResult]) -> str:
    if not checks:
        return "FAIL"
    statuses = {c.status for c in checks}
    if "FAIL" in statuses:
        return "FAIL"
    if "PARTIAL" in statuses:
        return "PARTIAL"
    return "PASS"


def checked_analysis(name, function, *args):
    try:
        result = function(*args)
        if not result:
            raise ValueError('Analyzer produced no mandatory results')
        return result
    except Exception as exc:
        return [CheckResult(name, 'FAIL', str(exc))]


def main() -> int:
    args = parse_args()
    if (not args.icarion_bin.is_file() or not os.access(args.icarion_bin, os.X_OK)):
        raise SystemExit(f"icarion binary not found: {args.icarion_bin}")

    OUT_DIR.mkdir(parents=True, exist_ok=False)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    base_cfg = OUT_DIR / "output_diag_primary_config.json"
    base_h5 = OUT_DIR / "output_diag_primary.h5"
    base_log = LOG_DIR / "output_diag_primary.log"

    default_cfg = OUT_DIR / "output_diag_default_config.json"
    default_h5 = OUT_DIR / "output_diag_default.h5"
    default_log = LOG_DIR / "output_diag_default.log"

    cap_cfg = OUT_DIR / "output_diag_cap_config.json"
    cap_h5 = OUT_DIR / "output_diag_cap.h5"
    cap_log = LOG_DIR / "output_diag_cap.log"

    with open(base_cfg, "w", encoding="utf-8") as f:
        json.dump(build_config(args, OUT_DIR, base_h5.name, traj_mode="minimal"), f, indent=2)
    with open(default_cfg, "w", encoding="utf-8") as f:
        json.dump(build_config(args, OUT_DIR, default_h5.name, traj_mode="full"), f, indent=2)
    # Empty reaction database supplies a small external input without enabling reactions.
    small_db = OUT_DIR / "empty_reactions.json"
    capped_config = prepare_cap_config(args, OUT_DIR, cap_h5.name)
    with open(cap_cfg, "w", encoding="utf-8") as f:
        json.dump(capped_config, f, indent=2)

    checks: list[CheckResult] = []
    case_ok = {'primary': False, 'full': False, 'embed_cap': False}

    rc, elapsed, _ = run_case(args, base_cfg, base_log)
    if rc != 0:
        checks.append(CheckResult("primary_run", "FAIL", f"simulation rc={rc}"))
    elif not base_h5.exists():
        checks.append(CheckResult("primary_run", "FAIL", "HDF5 output missing"))
    else:
        checks.append(CheckResult("primary_run", "PASS", f"completed in {elapsed:.2f}s"))
        analysis = checked_analysis('primary_analysis', check_minimal_and_deep, base_h5)
        checks.extend(analysis)
        case_ok['primary'] = summarize_status(analysis) == 'PASS'

    rc_default, elapsed_default, _ = run_case(args, default_cfg, default_log)
    if rc_default != 0:
        checks.append(CheckResult("full_mode_run", "FAIL", f"simulation rc={rc_default}"))
    elif not default_h5.exists():
        checks.append(CheckResult("full_mode_run", "FAIL", "HDF5 output missing"))
    else:
        checks.append(CheckResult("full_mode_run", "PASS", f"completed in {elapsed_default:.2f}s"))
        # Compare minimal vs full if both succeeded
        if base_h5.exists() and default_h5.exists():
            analysis = checked_analysis('full_analysis', compare_minimal_vs_default, base_h5, default_h5)
            checks.extend(analysis)
            case_ok['full'] = summarize_status(analysis) == 'PASS'

    rc2, elapsed2, _ = run_case(
        args,
        cap_cfg,
        cap_log,
        extra_env={"ICARION_HDF5_MAX_EMBED_BYTES": str(args.embed_cap_bytes)},
    )
    if rc2 != 0:
        checks.append(CheckResult("embed_cap_run", "FAIL", f"simulation rc={rc2}"))
    elif not cap_h5.exists():
        checks.append(CheckResult("embed_cap_run", "FAIL", "cap-run HDF5 output missing"))
    else:
        checks.append(CheckResult("embed_cap_run", "PASS", f"completed in {elapsed2:.2f}s"))
        analysis = checked_analysis('embed_cap_analysis', check_embed_cap, cap_h5, args.embed_cap_bytes)
        if args.embed_cap_bytes == 1024:
            with h5py.File(cap_h5, 'r') as output:
                blobs = output['metadata/reproducibility/input_blobs']
                witnessed = (small_db.stat().st_size <= 1024 < SPECIES_DB.stat().st_size
                             and 'reaction_db_json' in blobs and 'species_db_json' not in blobs)
            analysis.append(CheckResult('embed_small_and_large_sources', 'PASS' if witnessed else 'FAIL',
                                        'Small reaction input embedded; bundled species database omitted'))
        checks.extend(analysis)
        case_ok['embed_cap'] = summarize_status(analysis) == 'PASS'

    status = summarize_status(checks)

    payload = {
        "script": "validate_output_diagnostics_e2e.py",
        "status": status,
        "inputs": {
            "species": args.species,
            "gas": args.gas,
            "pressure_pa": args.pressure_pa,
            "temperature_k": args.temperature_k,
            "ion_count": args.ion_count,
            "dt_s": args.dt_s,
            "total_time_s": args.total_time_s,
            "embed_cap_bytes": args.embed_cap_bytes,
        },
        "checks": [c.__dict__ for c in checks],
        "artifacts": {
            "primary_h5": str(base_h5),
            "primary_log": str(base_log),
            "default_h5": str(default_h5),
            "default_log": str(default_log),
            "cap_h5": str(cap_h5),
            "cap_log": str(cap_log),
        },
    }

    out_json = OUT_DIR / "output_diagnostics_gate_summary.json"
    payload['completion'] = case_counts([
        case_evidence('primary', base_log, base_h5, case_ok['primary']),
        case_evidence('full', default_log, default_h5, case_ok['full']),
        case_evidence('embed_cap', cap_log, cap_h5, case_ok['embed_cap'])])
    payload['physical_status'] = 'PHYSICAL_VALIDATION_NOT_ESTABLISHED'
    out_md = OUT_DIR / "output_diagnostics_gate_summary.md"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    lines = [
        "# Output Diagnostics E2E Gate Summary",
        "",
        f"Status: {status}",
        "",
        "## Checks",
    ]
    for c in checks:
        lines.append(f"- {c.name}: {c.status} - {c.note}")
    lines += [
        "",
        "## Artifacts",
        f"- JSON: {out_json}",
        f"- Primary (Minimal) H5: {base_h5}",
        f"- Full Mode H5: {default_h5}",
        f"- Cap Test (Minimal) H5: {cap_h5}",
    ]
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"Wrote: {out_json}")
    print(f"Wrote: {out_md}")
    print(f"Gate: {status}")

    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
