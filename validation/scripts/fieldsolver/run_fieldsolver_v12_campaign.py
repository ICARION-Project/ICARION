#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Run focused v1.2 FieldSolver validation campaigns.

The campaign covers three layers:
1. analytic parallel-plate checks for FD, rotational FEM, and fem_tet,
2. coarse/base/fine convergence for an analytic annular radial field,
3. backend comparison for FD vs rotational FEM on the same annular RZ geometry.

OpenMP scaling is available as an opt-in fem_tet run because it can be heavy.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
from script_process import executable_command
import time
from dataclasses import replace
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
from field_array_hdf5 import load_field_array_hdf5
from fieldsolver_validation import (
    RELEASE_GATE_POLICY,
    RunResult,
    ThresholdPolicy,
    annular_limits_for_case,
    diagnostic_result,
    evaluate_convergence,
    evaluate_limits,
    failure_result,
    final_status,
)

ROOT = Path(__file__).resolve().parents[3]


def fieldsolver_binary(user_path: str | None) -> Path:
    if user_path:
        return Path(user_path)
    candidate = ROOT / "build" / "src" / "fieldsolver"
    if candidate.exists():
        return candidate
    raise SystemExit("Could not find build/src/fieldsolver; build target `fieldsolver` first.")


def axis(start: float, stop: float, count: int) -> list[float]:
    return np.linspace(start, stop, count).astype(float).tolist()


def write_json(path: Path, data: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def run_fieldsolver(binary: Path, config: Path, threads: int | None = None) -> tuple[float, int]:
    env = os.environ.copy()
    if threads is not None:
        env["OMP_NUM_THREADS"] = str(threads)
    start = time.perf_counter()
    completed = subprocess.run(executable_command([str(binary), "--config", str(config)]), cwd=ROOT, env=env, check=False)
    return time.perf_counter() - start, completed.returncode


def load_field_array(path: Path, require_all_valid: bool = True) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    return load_field_array_hdf5(path, require_all_valid=require_all_valid)


def max_metrics_against_plate(output: Path) -> dict[str, float]:
    _x, _y, z, ex, ey, ez, phi = load_field_array(output)
    return {
        "phi_max_abs": float(np.max(np.abs(phi - z[None, None, :]))),
        "ex_max_abs": float(np.max(np.abs(ex))),
        "ey_max_abs": float(np.max(np.abs(ey))),
        "ez_max_abs": float(np.max(np.abs(ez + 1.0))),
    }


def max_metrics_against_annular(output: Path, r_min_m: float, r_max_m: float) -> dict[str, float]:
    x, y, _z, ex, ey, ez, phi = load_field_array(output)
    log_ratio = np.log(r_max_m / r_min_m)
    xx = x[:, None, None]
    yy = y[None, :, None]
    rr = np.sqrt(xx * xx + yy * yy)
    expected_phi = np.log(rr / r_min_m) / log_ratio
    expected_ex = -xx / (rr * rr * log_ratio)
    expected_ey = -yy / (rr * rr * log_ratio)
    expected_ez = np.zeros_like(ez)
    metrics: dict[str, float] = {}
    for label, value, expected in (
        ("phi", phi, expected_phi),
        ("Ex", ex, expected_ex),
        ("Ey", ey, expected_ey),
        ("Ez", ez, expected_ez),
    ):
        diff = value - expected
        rms = float(np.sqrt(np.mean(diff * diff)))
        expected_rms = float(np.sqrt(np.mean(expected * expected)))
        metrics[f"{label}_max_abs"] = float(np.max(np.abs(diff)))
        metrics[f"{label}_rms"] = rms
        if expected_rms > 1e-12:
            metrics[f"{label}_rel_rms"] = rms / expected_rms
    return metrics


def max_metrics_against_reference(output: Path, reference: Path) -> dict[str, float]:
    values = load_field_array(output)[3:]
    ref_values = load_field_array(reference)[3:]
    labels = ("Ex", "Ey", "Ez", "phi")
    ref_rms_values = [float(np.sqrt(np.mean(ref * ref))) for ref in ref_values]
    rel_floor = 1e-4 * max(ref_rms_values)
    metrics: dict[str, float] = {}
    for label, value, ref, ref_rms in zip(labels, values, ref_values, ref_rms_values):
        diff = value - ref
        rms = float(np.sqrt(np.mean(diff * diff)))
        metrics[f"{label}_max_abs"] = float(np.max(np.abs(diff)))
        metrics[f"{label}_rms"] = rms
        if ref_rms > rel_floor:
            metrics[f"{label}_rel_rms"] = rms / ref_rms
    return metrics


def run_and_evaluate(
    binary: Path,
    config_path: Path,
    output: Path,
    case: str,
    metric_loader: Any,
    limits: tuple[Any, ...],
    threads: int | None = None,
) -> RunResult:
    try:
        output.unlink()
    except FileNotFoundError:
        pass
    seconds, returncode = run_fieldsolver(binary, config_path, threads=threads)
    if returncode != 0:
        return failure_result(case, output, seconds, f"{case}: solver exited with code {returncode}")
    if not output.exists():
        return failure_result(case, output, seconds, f"{case}: solver exited successfully but did not create expected output {output}")
    try:
        metrics = metric_loader(output)
    except Exception as exc:
        return failure_result(case, output, seconds, f"{case}: failed to load/evaluate output: {exc}")
    return evaluate_limits(case, output, seconds, metrics, limits)


def rotational_plate_config(backend: str, output: Path, r_nodes: int, z_nodes: int) -> dict[str, Any]:
    return {
        "fieldsolver": {
            "backend": backend,
            "geometry": {
                "source": "inline",
                "type": "rotational_symmetric",
                "domain": {"r_min_m": 0.0, "r_max_m": 1.0, "z_min_m": 0.0, "z_max_m": 1.0},
            },
            "boundaries": [
                {"target": "z_min", "type": "dirichlet", "potential_V": 0.0},
                {"target": "z_max", "type": "dirichlet", "potential_V": 1.0},
                {"target": "r_max", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
            ],
            "outputs": [
                {
                    "id": "runtime",
                    "kind": "cartesian_field_array",
                    "path": str(output),
                    "grid": {
                        "x_m": axis(0.1, 0.8, 9),
                        "y_m": [0.0, 0.2],
                        "z_m": axis(0.1, 0.9, 17),
                    },
                }
            ],
            "numerics": {
                "tolerance": 1e-10,
                "max_iterations": 50000,
                "relaxation": 1.7,
                "grid": {"r_nodes": r_nodes, "z_nodes": z_nodes},
            },
        }
    }


def rotational_annular_config(backend: str, output: Path, r_nodes: int, z_nodes: int, sample_n: int) -> dict[str, Any]:
    r_min_m = 0.01
    r_max_m = 0.02
    return {
        "fieldsolver": {
            "backend": backend,
            "geometry": {
                "source": "inline",
                "type": "rotational_symmetric",
                "domain": {"r_min_m": r_min_m, "r_max_m": r_max_m, "z_min_m": 0.0, "z_max_m": 0.04},
            },
            "boundaries": [
                {"target": "r_min", "type": "dirichlet", "potential_V": 0.0},
                {"target": "r_max", "type": "dirichlet", "potential_V": 1.0},
                {"target": "z_min", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
                {"target": "z_max", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
            ],
            "outputs": [
                {
                    "id": "runtime",
                    "kind": "cartesian_field_array",
                    "path": str(output),
                    "grid": {
                        "x_m": axis(r_min_m + 0.001, r_max_m - 0.001, sample_n),
                        "y_m": [0.0, 1e-9],
                        "z_m": axis(0.004, 0.036, 11),
                    },
                }
            ],
            "numerics": {
                "tolerance": 1e-8,
                "max_iterations": 50000,
                "relaxation": 1.7,
                "grid": {"r_nodes": r_nodes, "z_nodes": z_nodes},
            },
        }
    }


def write_structured_tet_mesh(path: Path, n: int) -> None:
    nodes_per_axis = n + 1

    def node_id(i: int, j: int, k: int) -> int:
        return 1 + i + nodes_per_axis * (j + nodes_per_axis * k)

    with path.open("w", encoding="utf-8") as handle:
        handle.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        handle.write("$PhysicalNames\n7\n")
        handle.write('2 1 "x_min_group"\n2 2 "x_max_group"\n')
        handle.write('2 3 "y_min_group"\n2 4 "y_max_group"\n')
        handle.write('2 5 "z_min_group"\n2 6 "z_max_group"\n')
        handle.write('3 7 "volume_group"\n$EndPhysicalNames\n')
        handle.write(f"$Nodes\n{nodes_per_axis**3}\n")
        for k in range(nodes_per_axis):
            for j in range(nodes_per_axis):
                for i in range(nodes_per_axis):
                    handle.write(f"{node_id(i, j, k)} {i / n:.17g} {j / n:.17g} {k / n:.17g}\n")
        handle.write("$EndNodes\n")
        handle.write(f"$Elements\n{12 * n * n + 6 * n**3}\n")
        element_id = 0

        def tri(physical: int, a: int, b: int, c: int) -> None:
            nonlocal element_id
            element_id += 1
            handle.write(f"{element_id} 2 2 {physical} 0 {a} {b} {c}\n")

        def tet(a: int, b: int, c: int, d: int) -> None:
            nonlocal element_id
            element_id += 1
            handle.write(f"{element_id} 4 2 7 0 {a} {b} {c} {d}\n")

        for j in range(n):
            for i in range(n):
                tri(5, node_id(i, j, 0), node_id(i + 1, j, 0), node_id(i + 1, j + 1, 0))
                tri(5, node_id(i, j, 0), node_id(i + 1, j + 1, 0), node_id(i, j + 1, 0))
                tri(6, node_id(i, j, n), node_id(i + 1, j + 1, n), node_id(i + 1, j, n))
                tri(6, node_id(i, j, n), node_id(i, j + 1, n), node_id(i + 1, j + 1, n))
        for k in range(n):
            for j in range(n):
                tri(1, node_id(0, j, k), node_id(0, j + 1, k + 1), node_id(0, j, k + 1))
                tri(1, node_id(0, j, k), node_id(0, j + 1, k), node_id(0, j + 1, k + 1))
                tri(2, node_id(n, j, k), node_id(n, j, k + 1), node_id(n, j + 1, k + 1))
                tri(2, node_id(n, j, k), node_id(n, j + 1, k + 1), node_id(n, j + 1, k))
        for k in range(n):
            for i in range(n):
                tri(3, node_id(i, 0, k), node_id(i, 0, k + 1), node_id(i + 1, 0, k + 1))
                tri(3, node_id(i, 0, k), node_id(i + 1, 0, k + 1), node_id(i + 1, 0, k))
                tri(4, node_id(i, n, k), node_id(i + 1, n, k + 1), node_id(i, n, k + 1))
                tri(4, node_id(i, n, k), node_id(i + 1, n, k), node_id(i + 1, n, k + 1))
        for k in range(n):
            for j in range(n):
                for i in range(n):
                    n000, n100 = node_id(i, j, k), node_id(i + 1, j, k)
                    n010, n110 = node_id(i, j + 1, k), node_id(i + 1, j + 1, k)
                    n001, n101 = node_id(i, j, k + 1), node_id(i + 1, j, k + 1)
                    n011, n111 = node_id(i, j + 1, k + 1), node_id(i + 1, j + 1, k + 1)
                    tet(n000, n100, n110, n111)
                    tet(n000, n110, n010, n111)
                    tet(n000, n010, n011, n111)
                    tet(n000, n011, n001, n111)
                    tet(n000, n001, n101, n111)
                    tet(n000, n101, n100, n111)
        handle.write("$EndElements\n")


def fem_tet_plate_config(mesh: Path, output: Path, sample_n: int) -> dict[str, Any]:
    return {
        "fieldsolver": {
            "backend": "fem_tet",
            "geometry": {
                "source": "inline",
                "type": "imported_mesh",
                "mesh_file": str(mesh),
                "electrodes": [
                    {"id": "bottom", "physical_group": "z_min_group"},
                    {"id": "top", "physical_group": "z_max_group"},
                    {"id": "x_min", "physical_group": "x_min_group"},
                    {"id": "x_max", "physical_group": "x_max_group"},
                    {"id": "y_min", "physical_group": "y_min_group"},
                    {"id": "y_max", "physical_group": "y_max_group"},
                ],
            },
            "boundaries": [
                {"target": "bottom", "type": "dirichlet", "potential_V": 0.0},
                {"target": "top", "type": "dirichlet", "potential_V": 1.0},
                {"target": "x_min", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
                {"target": "x_max", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
                {"target": "y_min", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
                {"target": "y_max", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
            ],
            "outputs": [
                {
                    "id": "runtime",
                    "kind": "cartesian_field_array",
                    "path": str(output),
                    "grid": {
                        "x_m": axis(0.05, 0.95, sample_n),
                        "y_m": axis(0.05, 0.95, sample_n),
                        "z_m": axis(0.05, 0.95, sample_n),
                    },
                }
            ],
            "numerics": {"tolerance": 1e-12, "max_iterations": 50000},
        }
    }


def run_analytic(binary: Path, run_dir: Path, tet_cells: int, policy: ThresholdPolicy) -> list[RunResult]:
    cases = [
        ("analytic_fd", rotational_plate_config("rotational_symmetric_fd", run_dir / "analytic_fd.h5", 31, 51)),
        ("analytic_rot_fem", rotational_plate_config("rotational_symmetric_fem", run_dir / "analytic_rot_fem.h5", 17, 33)),
    ]
    mesh = run_dir / f"analytic_fem_tet_{tet_cells}.msh"
    write_structured_tet_mesh(mesh, tet_cells)
    cases.append(("analytic_fem_tet", fem_tet_plate_config(mesh, run_dir / "analytic_fem_tet.h5", 17)))

    results: list[RunResult] = []
    for name, config in cases:
        config_path = run_dir / f"{name}.json"
        output = Path(config["fieldsolver"]["outputs"][0]["path"])
        write_json(config_path, config)
        results.append(run_and_evaluate(binary, config_path, output, name, max_metrics_against_plate, policy.plate))
        print_result(results[-1])
    return results


def run_convergence(binary: Path, run_dir: Path, preset: str, policy: ThresholdPolicy) -> list[RunResult]:
    r_min_m = 0.01
    r_max_m = 0.02
    if preset == "full":
        levels = {
            "fd": [("coarse", 41, 121), ("base", 61, 181), ("fine", 81, 241)],
            "rot_fem": [("coarse", 21, 61), ("base", 31, 91), ("fine", 41, 121)],
        }
        sample_n = 31
    else:
        levels = {
            "fd": [("coarse", 25, 81), ("base", 35, 111), ("fine", 45, 141)],
            "rot_fem": [("coarse", 15, 41), ("base", 21, 61), ("fine", 27, 81)],
        }
        sample_n = 21

    results: list[RunResult] = []
    outputs: dict[str, dict[str, Path]] = {}
    level_results: dict[str, dict[str, RunResult]] = {}
    for backend_key, level_specs in levels.items():
        backend = "rotational_symmetric_fd" if backend_key == "fd" else "rotational_symmetric_fem"
        outputs[backend_key] = {}
        level_results[backend_key] = {}
        for level, r_nodes, z_nodes in level_specs:
            name = f"convergence_{backend_key}_{level}"
            output = run_dir / f"{name}.h5"
            config_path = run_dir / f"{name}.json"
            write_json(config_path, rotational_annular_config(backend, output, r_nodes, z_nodes, sample_n))
            outputs[backend_key][level] = output
            result = run_and_evaluate(
                binary,
                config_path,
                output,
                name,
                lambda path, r_min_m=r_min_m, r_max_m=r_max_m: max_metrics_against_annular(path, r_min_m, r_max_m),
                annular_limits_for_case(name, policy),
            )
            level_results[backend_key][level] = result
            results.append(result)
            print_result(results[-1])
        trend = evaluate_convergence(backend_key, level_results[backend_key], policy)
        results.append(trend)
        print_result(trend)

    for backend_key, backend_outputs in outputs.items():
        reference = backend_outputs["fine"]
        for level in ("coarse", "base"):
            try:
                metrics = max_metrics_against_reference(backend_outputs[level], reference)
                result = diagnostic_result(f"convergence_error_{backend_key}_{level}_vs_fine", backend_outputs[level], 0.0, metrics)
            except Exception as exc:
                result = diagnostic_result(
                    f"convergence_error_{backend_key}_{level}_vs_fine",
                    backend_outputs[level],
                    0.0,
                    {},
                    f"diagnostic comparison unavailable: {exc}",
                )
            results.append(result)
            print_result(results[-1])
    return results


def run_backend_comparison(binary: Path, run_dir: Path, preset: str, policy: ThresholdPolicy) -> list[RunResult]:
    r_min_m = 0.01
    r_max_m = 0.02
    if preset == "full":
        fd_grid = (81, 241)
        fem_grid = (41, 121)
        sample_n = 31
    else:
        fd_grid = (45, 141)
        fem_grid = (27, 81)
        sample_n = 21

    configs = [
        ("backend_fd", "rotational_symmetric_fd", fd_grid),
        ("backend_rot_fem", "rotational_symmetric_fem", fem_grid),
    ]
    outputs: dict[str, Path] = {}
    results: list[RunResult] = []
    for name, backend, (r_nodes, z_nodes) in configs:
        output = run_dir / f"{name}.h5"
        config_path = run_dir / f"{name}.json"
        write_json(config_path, rotational_annular_config(backend, output, r_nodes, z_nodes, sample_n))
        outputs[name] = output
        result = run_and_evaluate(
            binary,
            config_path,
            output,
            name,
            lambda path, r_min_m=r_min_m, r_max_m=r_max_m: max_metrics_against_annular(path, r_min_m, r_max_m),
            annular_limits_for_case(name, policy),
        )
        results.append(result)
        print_result(results[-1])

    try:
        metrics = max_metrics_against_reference(outputs["backend_fd"], outputs["backend_rot_fem"])
        results.append(evaluate_limits("backend_compare_fd_vs_rot_fem", outputs["backend_fd"], 0.0, metrics, policy.backend_compare))
    except Exception as exc:
        results.append(failure_result("backend_compare_fd_vs_rot_fem", outputs.get("backend_fd", run_dir), 0.0, f"backend_compare_fd_vs_rot_fem: failed to compare outputs: {exc}"))
    print_result(results[-1])
    return results


def run_scaling(binary: Path, run_dir: Path, tet_cells: int, sample_n: int, threads: list[int], policy: ThresholdPolicy) -> list[RunResult]:
    mesh = run_dir / f"scaling_fem_tet_{tet_cells}.msh"
    write_structured_tet_mesh(mesh, tet_cells)
    results: list[RunResult] = []
    for thread_count in threads:
        name = f"scaling_fem_tet_t{thread_count}"
        output = run_dir / f"{name}.h5"
        config_path = run_dir / f"{name}.json"
        write_json(config_path, fem_tet_plate_config(mesh, output, sample_n))
        result = run_and_evaluate(binary, config_path, output, name, max_metrics_against_plate, policy.plate, threads=thread_count)
        result = replace(result, metrics={**result.metrics, "threads": float(thread_count)})
        results.append(result)
        print_result(results[-1])
    return results


def print_result(result: RunResult) -> None:
    metric_text = " ".join(f"{key}={value:.3e}" for key, value in result.metrics.items())
    reason_text = f" reason={result.reason}" if result.reason else ""
    print(f"{result.status} {result.case} seconds={result.seconds:.2f} {metric_text}{reason_text}")


def write_summary(path: Path, results: list[RunResult]) -> None:
    keys = sorted({key for result in results for key in result.metrics})
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["case", "status", "reason", "limits", "seconds", "output", *keys])
        writer.writeheader()
        for result in results:
            row: dict[str, Any] = {
                "case": result.case,
                "status": result.status,
                "reason": result.reason,
                "limits": json.dumps(result.limits or {}, sort_keys=True, separators=(",", ":")),
                "seconds": f"{result.seconds:.6g}",
                "output": str(result.output),
            }
            row.update({key: f"{value:.6g}" for key, value in result.metrics.items()})
            writer.writerow(row)


def parse_threads(value: str) -> list[int]:
    threads = [int(item.strip()) for item in value.split(",") if item.strip()]
    if not threads or any(item < 1 for item in threads):
        raise argparse.ArgumentTypeError("threads must be a comma-separated list of positive integers")
    return threads


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fieldsolver", default=None, help="Path to fieldsolver executable")
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--preset", choices=("smoke", "full"), default="smoke")
    parser.add_argument("--skip-analytic", action="store_true")
    parser.add_argument("--skip-convergence", action="store_true")
    parser.add_argument("--skip-backend-comparison", action="store_true")
    parser.add_argument("--include-scaling", action="store_true")
    parser.add_argument("--analytic-tet-cells", type=int, default=8)
    parser.add_argument("--scaling-tet-cells", type=int, default=48)
    parser.add_argument("--scaling-grid-n", type=int, default=81)
    parser.add_argument("--scaling-threads", type=parse_threads, default=parse_threads("1,2,4,8"))
    parser.add_argument(
        "--threshold-scale",
        type=float,
        default=1.0,
        help="Exploratory override: multiply all committed release-gate thresholds by this positive factor",
    )
    args = parser.parse_args()

    binary = fieldsolver_binary(args.fieldsolver)
    try:
        policy = RELEASE_GATE_POLICY.scaled(args.threshold_scale)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc
    if args.output_dir is None:
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        run_dir = ROOT / "validation" / "runs" / f"fieldsolver_v12_campaign_{stamp}"
    else:
        run_dir = args.output_dir if args.output_dir.is_absolute() else ROOT / args.output_dir
    run_dir.mkdir(parents=True, exist_ok=True)

    print(f"FieldSolver campaign output: {run_dir}")
    if args.threshold_scale != 1.0:
        print(f"Using exploratory threshold scale: {args.threshold_scale:g}")
    results: list[RunResult] = []
    if not args.skip_analytic:
        results.extend(run_analytic(binary, run_dir, args.analytic_tet_cells, policy))
    if not args.skip_convergence:
        results.extend(run_convergence(binary, run_dir, args.preset, policy))
    if not args.skip_backend_comparison:
        results.extend(run_backend_comparison(binary, run_dir, args.preset, policy))
    if args.include_scaling:
        results.extend(run_scaling(binary, run_dir, args.scaling_tet_cells, args.scaling_grid_n, args.scaling_threads, policy))

    summary = run_dir / "summary.csv"
    write_summary(summary, results)
    print(f"Summary: {summary}")
    exit_code, message = final_status(results)
    print(message)
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
