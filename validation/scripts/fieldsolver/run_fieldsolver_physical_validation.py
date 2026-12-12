#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Run the FieldSolver physical release-validation campaign."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import platform
import signal
import subprocess
from script_process import executable_command
import sys
import time
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

import h5py
import numpy as np
from field_array_hdf5 import load_field_array_hdf5
from fieldsolver_validation import (
    FAIL,
    MetricLimit,
    RunResult,
    diagnostic_result,
    evaluate_limits,
    failure_result,
    final_status,
)
from p2_fem_reference import (
    evaluate_solution as evaluate_tet_reference,
)
from p2_fem_reference import (
    load_gmsh_tet_mesh as load_tet_reference_mesh,
)
from p2_fem_reference import (
    solve_dirichlet_laplace as solve_tet_reference,
)
from physical_validation import (
    DEFAULT_THRESHOLDS,
    EPSILON0,
    Threshold,
    checked_trilinear_sample,
    coaxial_solution,
    compare_trajectories,
    compare_trajectory_to_closed_form,
    evaluate_p1_on_tetrahedra,
    load_thresholds,
    load_trajectory_hdf5,
    observed_order,
    observed_order_fit,
    parallel_plate_solution,
    require_module,
    scalar_error_metrics,
    vector_error_metrics,
)
from run_fieldsolver_v12_campaign import (
    fem_tet_plate_config,
    rotational_annular_config,
    rotational_plate_config,
    write_structured_tet_mesh,
)

ROOT = Path(__file__).resolve().parents[3]
SMOKE_CASES = ("PV-01", "PV-02", "PV-05", "PV-07", "PV-10")
RELEASE_CASES = tuple(f"PV-{idx:02d}" for idx in range(1, 11))
SMOKE_EXPECTED_SUBCASES = (
    "PV-01.rot_fd",
    "PV-01.rot_fem",
    "PV-01.tet_fem",
    "PV-02.rot_fd",
    "PV-05.rot_fd",
    "PV-07.tet_fem",
    "PV-07.runtime_composition",
    "PV-10.unit.dt",
    "PV-10.unit.dt_half",
    "PV-10.scale_0p4.dt",
    "PV-10.scale_0p4.dt_half",
)
RELEASE_EXPECTED_SUBCASES = (
    "PV-01.rot_fd",
    "PV-01.rot_fem",
    "PV-01.tet_fem",
    "PV-02.rot_fd",
    "PV-02.rot_fem",
    "PV-02.tet_fem",
    "PV-03.parallel_plate",
    "PV-03.coaxial",
    "PV-04.rot_fem_vs_tet",
    "PV-05.rot_fd",
    "PV-05.rot_fem",
    "PV-05.tet_fem",
    "PV-06.floating_q_rot_fd",
    "PV-06.floating_q_rot_fem",
    "PV-06.floating_q_tet_fem",
    "PV-07.tet_fem",
    "PV-07.runtime_composition",
    "PV-08.rot_fd_refinement",
    "PV-08.rot_fem_refinement",
    "PV-08.tet_fem_refinement",
    "PV-09.independent_fem",
    "PV-10.unit.dt",
    "PV-10.unit.dt_half",
    "PV-10.scale_0p4.dt",
    "PV-10.scale_0p4.dt_half",
)
AMU_TO_KG = 1.66053906660e-27
ELEM_CHARGE_C = 1.602176634e-19
PV10_SPECIES = "H3O+"
PV10_INITIAL_POSITION = np.array([[0.0, 0.0, 0.005]], dtype=float)
PV10_INITIAL_VELOCITY = np.array([[10.0, -5.0, 20.0]], dtype=float)


@dataclass(frozen=True)
class PhysicalContext:
    output_dir: Path
    thresholds: dict[str, dict[str, Threshold]]
    fieldsolver: Path | None
    icarion_main: Path | None
    builder: Path | None
    reference_solver: str
    preset: str
    builder_timeout_s: float
    fieldsolver_timeout_s: float
    runtime_timeout_s: float
    pv10_negative_control: str = "none"
    pv07_negative_control: str = "none"
    pv08_mode: str = "all"
    tet_element_order: int = 1


@dataclass(frozen=True)
class PhysicalCase:
    case_id: str
    title: str
    run: Callable[[PhysicalContext, Path], list[RunResult]]


@dataclass(frozen=True)
class ProcessResult:
    seconds: float
    returncode: int
    stdout: Path
    stderr: Path
    timed_out: bool = False
    timeout_s: float | None = None


def sha256_file(path: Path | None) -> str | None:
    if path is None or not path.exists() or not path.is_file():
        return None
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def as_limits(thresholds: dict[str, Threshold], metric_names: set[str] | None = None) -> tuple[object, ...]:
    from fieldsolver_validation import MetricLimit

    return tuple(
        MetricLimit(name, spec.limit, spec.comparator)
        for name, spec in thresholds.items()
        if spec.gated and (metric_names is None or name in metric_names)
    )


def artifact_hashes(paths: dict[str, Path | None]) -> dict[str, str | None]:
    return {name: sha256_file(path) for name, path in sorted(paths.items())}


def with_artifacts(result: RunResult, paths: dict[str, Path | None]) -> RunResult:
    merged = dict(result.artifacts or {})
    merged.update(artifact_hashes(paths))
    return replace(result, artifacts=merged)


def write_json(path: Path, data: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def executable_ok(path: Path | None) -> tuple[bool, str]:
    if path is None:
        return False, "path was not provided"
    if not path.exists():
        return False, f"{path} does not exist"
    if not path.is_file():
        return False, f"{path} is not a file"
    if not os.access(path, os.X_OK):
        return False, f"{path} is not executable"
    return True, ""


def required_executable_results(
    ctx: PhysicalContext,
    case_dir: Path,
    case_ids: list[str],
    *,
    fieldsolver: bool = False,
    icarion_main: bool = False,
    builder: bool = False,
) -> list[RunResult]:
    checks: dict[str, Path | None] = {}
    if fieldsolver:
        checks["fieldsolver"] = ctx.fieldsolver
    if icarion_main:
        checks["icarion_main"] = ctx.icarion_main
    if builder:
        checks["builder"] = ctx.builder
    failures = [f"{name}: {reason}" for name, path in checks.items() for ok, reason in [executable_ok(path)] if not ok]
    if not failures:
        return []
    results: list[RunResult] = []
    for case_id in case_ids:
        result = failure_result(case_id, case_dir / case_id / "metrics.json", 0.0, "; ".join(failures))
        write_case_metrics(case_dir / case_id, result)
        results.append(result)
    return results


def terminate_process_tree(process: subprocess.Popen[object]) -> None:
    if process.poll() is not None:
        return
    if os.name == "posix":
        try:
            os.killpg(process.pid, signal.SIGTERM)
        except ProcessLookupError:
            return
    else:
        # taskkill is the native process-tree operation; killing only the parent
        # leaves validation children alive after a timeout.
        subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"],
                       check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    try:
        process.wait(timeout=2.0)
        return
    except subprocess.TimeoutExpired:
        pass
    if os.name == "posix":
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            return
    else:
        process.kill()
    try:
        process.wait(timeout=2.0)
    except subprocess.TimeoutExpired:
        pass


def run_command(
    argv: list[str],
    cwd: Path,
    stdout: Path,
    stderr: Path,
    timeout_s: float,
    env: dict[str, str] | None = None,
) -> ProcessResult:
    if timeout_s <= 0.0:
        raise ValueError("timeout_s must be positive")
    cwd.mkdir(parents=True, exist_ok=True)
    stdout.parent.mkdir(parents=True, exist_ok=True)
    stderr.parent.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    with stdout.open("w", encoding="utf-8") as out, stderr.open("w", encoding="utf-8") as err:
        process = subprocess.Popen(
            executable_command(argv),
            cwd=cwd,
            env=env,
            stdout=out,
            stderr=err,
            text=True,
            start_new_session=(os.name == "posix"),
        )
        try:
            returncode = process.wait(timeout=timeout_s)
            timed_out = False
        except subprocess.TimeoutExpired:
            terminate_process_tree(process)
            returncode = process.poll()
            if returncode is None:
                returncode = -signal.SIGKILL if os.name == "posix" else -1
            timed_out = True
        except BaseException:
            terminate_process_tree(process)
            raise
    return ProcessResult(time.perf_counter() - start, int(returncode), stdout, stderr, timed_out, timeout_s if timed_out else None)


def run_geometry_builder(ctx: PhysicalContext, case_dir: Path, spec: dict[str, object], spec_name: str, mesh: Path, manifest: Path) -> tuple[ProcessResult | None, str, Path]:
    assert ctx.builder is not None
    spec_path = case_dir / "geometry" / spec_name
    write_json(spec_path, spec)
    mesh.unlink(missing_ok=True)
    manifest.unlink(missing_ok=True)
    env = dict(os.environ)
    try:
        ctx.builder.resolve().relative_to((ROOT / "tools").resolve())
        env["PYTHONPATH"] = str(ROOT)
    except ValueError:
        pass
    process = run_command(
        [str(ctx.builder), str(spec_path), "--mesh-output", str(mesh), "--geometry-output", str(manifest)],
        cwd=case_dir,
        stdout=case_dir / "builder.stdout.log",
        stderr=case_dir / "builder.stderr.log",
        timeout_s=ctx.builder_timeout_s,
        env=env,
    )
    if process.timed_out:
        return process, f"geometry builder {ctx.builder} timed out after {process.timeout_s:.3g}s for {case_dir.name}", spec_path
    if process.returncode != 0:
        return process, f"geometry builder exited with code {process.returncode}", spec_path
    if not mesh.exists():
        return process, f"geometry builder exited successfully but did not create mesh {mesh}", spec_path
    if not manifest.exists():
        return process, f"geometry builder exited successfully but did not create manifest {manifest}", spec_path
    try:
        verify_generated_geometry_manifest(manifest, mesh, spec_path)
    except Exception as exc:
        return process, f"generated geometry manifest/mesh verification failed: {exc}", spec_path
    return process, "", spec_path


def verify_generated_geometry_manifest(manifest: Path, mesh: Path, spec_path: Path) -> None:
    data = json.loads(manifest.read_text(encoding="utf-8"))
    mesh_manifest = data["mesh_manifest"]
    if mesh_manifest["sha256"] != sha256_file(mesh):
        raise ValueError("mesh sha256 mismatch")
    if mesh_manifest["source_spec_sha256"] != sha256_file(spec_path):
        raise ValueError("source spec sha256 mismatch")
    groups = {(int(group["dimension"]), int(group["tag"])): group for group in data["physical_groups"]}
    if (2, 1) not in groups:
        raise ValueError("missing surface physical group (2, 1)")
    if (3, 1) not in groups:
        raise ValueError("missing volume physical group (3, 1)")


def run_fieldsolver_config(ctx: PhysicalContext, case_dir: Path, config: dict[str, object], config_name: str, output: Path) -> tuple[ProcessResult | None, str]:
    assert ctx.fieldsolver is not None
    config_path = case_dir / "config" / config_name
    if config.get("fieldsolver", {}).get("backend") == "fem_tet":
        config = json.loads(json.dumps(config))
        config["fieldsolver"]["element_order"] = ctx.tet_element_order
    write_json(config_path, config)
    stale_removed = output.exists()
    output.unlink(missing_ok=True)
    process = run_command(
        [str(ctx.fieldsolver), "--config", str(config_path)],
        cwd=case_dir,
        stdout=case_dir / "stdout.log",
        stderr=case_dir / "stderr.log",
        timeout_s=ctx.fieldsolver_timeout_s,
        env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"},
    )
    if process.timed_out:
        return process, f"FieldSolver {ctx.fieldsolver} timed out after {process.timeout_s:.3g}s for {config_path.name}"
    if process.returncode != 0:
        return process, f"FieldSolver exited with code {process.returncode}"
    if not output.exists():
        return process, f"FieldSolver exited successfully but did not create expected output {output}"
    if stale_removed and output.stat().st_mtime < config_path.stat().st_mtime:
        return process, f"FieldSolver output {output} appears stale"
    return process, ""


def run_runtime_config(ctx: PhysicalContext, case_dir: Path, config: dict[str, object], config_name: str, output: Path) -> tuple[ProcessResult | None, str]:
    assert ctx.icarion_main is not None
    config_path = case_dir / "runtime" / config_name
    write_json(config_path, config)
    output.unlink(missing_ok=True)
    process = run_command(
        [str(ctx.icarion_main), str(config_path)],
        cwd=case_dir,
        stdout=case_dir / f"{config_path.stem}.stdout.log",
        stderr=case_dir / f"{config_path.stem}.stderr.log",
        timeout_s=ctx.runtime_timeout_s,
        env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"},
    )
    if process.timed_out:
        return process, f"icarion_main {ctx.icarion_main} timed out after {process.timeout_s:.3g}s for {config_path.name}"
    if process.returncode != 0:
        return process, f"icarion_main exited with code {process.returncode}"
    if not output.exists():
        return process, f"icarion_main exited successfully but did not create expected output {output}"
    return process, ""


def load_field(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    return load_field_array_hdf5(path, require_all_valid=True)


def field_vectors(ex: np.ndarray, ey: np.ndarray, ez: np.ndarray) -> np.ndarray:
    return np.stack([ex, ey, ez], axis=-1)


def trapezoid_integral(values: np.ndarray, x: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    x = np.asarray(x, dtype=float)
    if values.shape != x.shape or values.size < 2:
        raise ValueError("trapezoid_integral requires matching one-dimensional arrays with at least two values")
    return float(np.sum(0.5 * (values[:-1] + values[1:]) * np.diff(x)))


def plate_metrics_from_field(output: Path, v0: float, v1: float, length_m: float) -> dict[str, float]:
    _x, _y, z, ex, ey, ez, phi = load_field(output)
    z_grid = z[None, None, :]
    phi_ref, e_ref_line = parallel_plate_solution(z_grid, v0, v1, length_m)
    e_ref = np.zeros(phi.shape + (3,), dtype=float)
    e_ref[..., 2] = e_ref_line[..., 2]
    scalar = scalar_error_metrics(phi, phi_ref)
    vector = vector_error_metrics(field_vectors(ex, ey, ez), e_ref)
    return {
        "phi_nLinf": scalar["phi_nLinf"],
        "E_rel_L2": vector["E_rel_L2"],
        "E_transverse_max_abs": max(vector["Ex_abs_Linf"], vector["Ey_abs_Linf"]),
    }


def neumann_metrics_from_field(output: Path, normal_dphi_dn_v_m: float, length_m: float = 0.02) -> dict[str, float]:
    metrics = plate_metrics_from_field(output, 0.0, normal_dphi_dn_v_m * length_m, length_m)
    _x, _y, _z, _ex, _ey, ez, _phi = load_field(output)
    recovered_dphi_dn = -float(np.mean(ez[:, :, -1]))
    metrics["recovered_normal_derivative_rel_error"] = abs(recovered_dphi_dn - normal_dphi_dn_v_m) / max(abs(normal_dphi_dn_v_m), 1e-30)
    metrics["flux_rel_error"] = metrics["recovered_normal_derivative_rel_error"]
    metrics["recovered_dphi_dn_V_per_m"] = recovered_dphi_dn
    return metrics


def coaxial_metrics_from_field(output: Path, inner_radius_m: float, outer_radius_m: float, vin: float, vout: float, length_m: float) -> dict[str, float]:
    x, y, z, ex, ey, ez, phi = load_field(output)
    xx = x[:, None, None]
    yy = y[None, :, None]
    phi_ref, e_ref_xy = coaxial_solution(xx, yy, inner_radius_m, outer_radius_m, vin, vout)
    phi_ref = np.broadcast_to(phi_ref, phi.shape)
    e_ref = np.zeros(phi.shape + (3,), dtype=float)
    e_ref[..., 0] = np.broadcast_to(e_ref_xy[..., 0], phi.shape)
    e_ref[..., 1] = np.broadcast_to(e_ref_xy[..., 1], phi.shape)
    scalar = scalar_error_metrics(phi, phi_ref)
    vector = vector_error_metrics(field_vectors(ex, ey, ez), e_ref)

    x_index = int(np.argmin(np.abs(x - 0.015)))
    y_index = int(np.argmin(np.abs(y)))
    radius = abs(float(x[x_index]))
    er_samples = ex[x_index, y_index, :]
    dz = np.diff(z)
    weights = np.empty_like(z)
    weights[0] = dz[0] / 2.0
    weights[-1] = dz[-1] / 2.0
    weights[1:-1] = (dz[:-1] + dz[1:]) / 2.0
    effective_length = float(np.sum(weights))
    recovered_q = EPSILON0 * 2.0 * np.pi * radius * float(np.sum(er_samples * weights))
    expected_er = (vin - vout) / (radius * np.log(outer_radius_m / inner_radius_m))
    expected_q = EPSILON0 * 2.0 * np.pi * radius * effective_length * expected_er
    return {
        "phi_nLinf": scalar["phi_nLinf"],
        "E_rel_L2": vector["E_rel_L2"],
        "flux_rel_error": abs(recovered_q - expected_q) / max(abs(expected_q), 1e-30),
    }


def annular_point_cloud(
    radii: tuple[float, ...] = (0.0115, 0.013, 0.015, 0.017, 0.0185),
    z_values: tuple[float, ...] = (0.004, 0.012, 0.02, 0.028, 0.036),
    theta_values: tuple[float, ...] | None = None,
) -> np.ndarray:
    if theta_values is None:
        theta_values = tuple(float(item) for item in np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False))
    points = [
        [r * np.cos(theta), r * np.sin(theta), z]
        for r in radii
        for z in z_values
        for theta in theta_values
    ]
    return np.asarray(points, dtype=float)


def write_point_cloud(path: Path, points: np.ndarray) -> Path:
    write_json(
        path,
        {
            "coordinate_system": "cartesian",
            "units": "m",
            "shape": list(points.shape),
            "points": points.astype(float).tolist(),
        },
    )
    return path


def point_cylindrical_components(samples: dict[str, np.ndarray], points: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    x = points[:, 0]
    y = points[:, 1]
    radius = np.sqrt(x * x + y * y)
    if np.any(radius <= 0.0):
        raise ValueError("cylindrical components require non-zero radius")
    ex = samples["Ex"]
    ey = samples["Ey"]
    er = (ex * x + ey * y) / radius
    etheta = (-ex * y + ey * x) / radius
    return er, etheta, samples["Ez"]


def azimuthal_symmetry_metrics(samples: dict[str, np.ndarray], points: np.ndarray, vchar: float = 1.0) -> dict[str, float]:
    er, etheta, ez = point_cylindrical_components(samples, points)
    radii = np.round(np.sqrt(points[:, 0] * points[:, 0] + points[:, 1] * points[:, 1]), 12)
    z_values = np.round(points[:, 2], 12)
    phi_range = 0.0
    er_range = 0.0
    ez_range = 0.0
    for radius in sorted(set(radii.tolist())):
        for z_value in sorted(set(z_values.tolist())):
            mask = (radii == radius) & (z_values == z_value)
            if np.count_nonzero(mask) <= 1:
                continue
            phi_range = max(phi_range, float(np.ptp(samples["phi"][mask])) / max(abs(vchar), 1e-30))
            er_scale = max(float(np.mean(np.abs(er[mask]))), 1e-30)
            er_range = max(er_range, float(np.ptp(er[mask])) / er_scale)
            ez_range = max(ez_range, float(np.ptp(ez[mask])))
    field_norm = np.linalg.norm(np.column_stack([samples["Ex"], samples["Ey"], samples["Ez"]]), axis=1)
    characteristic_field = max(float(np.max(field_norm)), 1e-30)
    etheta_rel = float(np.max(np.abs(etheta)) / characteristic_field)
    return {
        "phi_azimuthal_rel_range": phi_range,
        "Er_azimuthal_rel_range": er_range,
        "Ez_azimuthal_abs_range": ez_range,
        "Ez_azimuthal_rel_range": ez_range / characteristic_field,
        "Ez_absolute_max": float(np.max(np.abs(ez))),
        "Ez_rms": float(np.sqrt(np.mean(ez * ez))),
        "Ez_p95_abs": float(np.percentile(np.abs(ez), 95.0)),
        "Etheta_rel_max": etheta_rel,
        "azimuthal_rel_variance": phi_range,
        "tangential_rel_max": etheta_rel,
    }


def coaxial_metrics_from_samples(
    output: Path,
    inner_radius_m: float,
    outer_radius_m: float,
    vin: float,
    vout: float,
    length_m: float,
    points: np.ndarray | None = None,
) -> dict[str, float]:
    if points is None:
        points = annular_point_cloud()
    samples = checked_trilinear_sample(output, points)
    phi_ref, e_ref_xy = coaxial_solution(points[:, 0], points[:, 1], inner_radius_m, outer_radius_m, vin, vout)
    e_ref = np.zeros(points.shape, dtype=float)
    e_ref[:, 0] = e_ref_xy[:, 0]
    e_ref[:, 1] = e_ref_xy[:, 1]
    observed_e = np.column_stack([samples["Ex"], samples["Ey"], samples["Ez"]])
    scalar = scalar_error_metrics(samples["phi"], phi_ref)
    vector = vector_error_metrics(observed_e, e_ref)
    er, etheta, ez = point_cylindrical_components(samples, points)
    flux = cylindrical_flux_metrics(output, inner_radius_m, outer_radius_m, vin, vout, length_m)
    metrics = {
        "phi_nLinf": scalar["phi_nLinf"],
        "E_rel_L2": vector["E_rel_L2"],
        "axial_field_max_abs": float(np.max(np.abs(ez))),
        "tangential_field_max_abs": float(np.max(np.abs(etheta))),
    }
    metrics.update(azimuthal_symmetry_metrics(samples, points, max(abs(vin - vout), 1e-30)))
    metrics.update(flux)
    metrics["flux_rel_error"] = max(flux["charge_rel_error_radius_1"], flux["charge_rel_error_radius_2"])
    return metrics


def cylindrical_flux_metrics(
    output: Path,
    inner_radius_m: float,
    outer_radius_m: float,
    vin: float,
    vout: float,
    length_m: float,
    radii: tuple[float, float] = (0.013, 0.017),
    n_theta: int = 24,
    n_z: int = 21,
) -> dict[str, float]:
    theta = np.linspace(0.0, 2.0 * np.pi, n_theta, endpoint=False)
    z = np.linspace(0.0, length_m, n_z)
    expected_er_factor = (vin - vout) / np.log(outer_radius_m / inner_radius_m)
    expected_q = EPSILON0 * 2.0 * np.pi * length_m * expected_er_factor
    recovered: list[float] = []
    metrics: dict[str, float] = {}
    for idx, radius in enumerate(radii, start=1):
        points = np.asarray(
            [[radius * np.cos(angle), radius * np.sin(angle), z_value] for z_value in z for angle in theta],
            dtype=float,
        )
        samples = checked_trilinear_sample(output, points)
        er, _etheta, _ez = point_cylindrical_components(samples, points)
        er_grid = er.reshape((n_z, n_theta))
        z_integral = trapezoid_integral(np.mean(er_grid, axis=1) * 2.0 * np.pi, z)
        q_recovered = EPSILON0 * radius * z_integral
        recovered.append(q_recovered)
        metrics[f"charge_recovered_radius_{idx}_C"] = q_recovered
        metrics[f"charge_rel_error_radius_{idx}"] = abs(q_recovered - expected_q) / max(abs(expected_q), 1e-30)
    metrics["charge_radius_consistency"] = abs(recovered[0] - recovered[1]) / max(abs(expected_q), 1e-30)
    return metrics


def common_point_comparison_metrics(candidate: Path, reference: Path, points: np.ndarray, vchar: float = 1.0) -> dict[str, float]:
    cand = checked_trilinear_sample(candidate, points)
    ref = checked_trilinear_sample(reference, points)
    scalar = scalar_error_metrics(cand["phi"], ref["phi"], max(abs(vchar), 1e-30))
    observed_e = np.column_stack([cand["Ex"], cand["Ey"], cand["Ez"]])
    reference_e = np.column_stack([ref["Ex"], ref["Ey"], ref["Ez"]])
    vector = vector_error_metrics(observed_e, reference_e)
    cand_er, cand_etheta, cand_ez = point_cylindrical_components(cand, points)
    ref_er, ref_etheta, ref_ez = point_cylindrical_components(ref, points)
    metrics = {
        "phi_nLinf": scalar["phi_nLinf"],
        "E_rel_L2": vector["E_rel_L2"],
        "Er_rel_L2": float(np.sqrt(np.mean((cand_er - ref_er) ** 2)) / max(float(np.sqrt(np.mean(ref_er * ref_er))), 1e-30)),
        "Ez_abs_Linf": float(np.max(np.abs(cand_ez - ref_ez))),
        "Etheta_abs_Linf": float(np.max(np.abs(cand_etheta - ref_etheta))),
    }
    metrics.update(azimuthal_symmetry_metrics(cand, points, vchar))
    return metrics


def annular_output_grid(spacing_m: float) -> dict[str, list[float]]:
    if spacing_m <= 0.0:
        raise ValueError("output spacing must be positive")
    return {
        "x_m": np.arange(-0.019, 0.019 + 0.5 * spacing_m, spacing_m).astype(float).tolist(),
        "y_m": np.arange(-0.019, 0.019 + 0.5 * spacing_m, spacing_m).astype(float).tolist(),
        "z_m": np.arange(0.0, 0.04 + 0.5 * spacing_m, spacing_m).astype(float).tolist(),
    }


def unique_sorted(
    values: np.ndarray,
    *,
    absolute_tolerance: float = 1e-12,
    relative_tolerance: float = 1e-12,
) -> list[float]:
    """Sort coordinates while removing trigonometric residue and near duplicates."""
    finite = np.asarray(values, dtype=float).ravel()
    if not np.all(np.isfinite(finite)):
        raise ValueError("coordinate list contains non-finite values")
    ordered = sorted(0.0 if abs(float(value)) <= absolute_tolerance else float(value) for value in finite)
    clustered: list[float] = []
    for value in ordered:
        if not clustered:
            clustered.append(value)
            continue
        tolerance = max(absolute_tolerance, relative_tolerance * max(abs(value), abs(clustered[-1])))
        if value - clustered[-1] <= tolerance:
            if clustered[-1] != 0.0 and value != 0.0:
                clustered[-1] = 0.5 * (clustered[-1] + value)
            continue
        clustered.append(value)
    return clustered


def annular_flux_points(length_m: float = 0.04, radii: tuple[float, float] = (0.013, 0.017), n_theta: int = 24, n_z: int = 21) -> np.ndarray:
    theta = np.linspace(0.0, 2.0 * np.pi, n_theta, endpoint=False)
    z = np.linspace(0.0, length_m, n_z)
    return np.asarray([[radius * np.cos(angle), radius * np.sin(angle), z_value] for radius in radii for z_value in z for angle in theta], dtype=float)


def exact_point_annular_grid(points: np.ndarray) -> dict[str, list[float]]:
    all_points = np.vstack([points, annular_flux_points()])
    return {
        "x_m": unique_sorted(all_points[:, 0]),
        "y_m": unique_sorted(all_points[:, 1]),
        "z_m": unique_sorted(all_points[:, 2]),
    }


def load_native_rz(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    with h5py.File(path, "r") as handle:
        r = np.asarray(handle["r"], dtype=float)
        z = np.asarray(handle["z"], dtype=float)
        phi = np.asarray(handle["phi"], dtype=float)
        er = np.asarray(handle["Er"], dtype=float)
        ez = np.asarray(handle["Ez"], dtype=float)
    require = [("r", r), ("z", z), ("phi", phi), ("Er", er), ("Ez", ez)]
    for name, values in require:
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{path}:{name} contains non-finite values")
    if phi.shape != (r.size, z.size) or er.shape != phi.shape or ez.shape != phi.shape:
        raise ValueError(f"{path}: native RZ dataset shapes are inconsistent")
    return r, z, phi, er, ez


def sample_native_rz(path: Path, rz_points: np.ndarray) -> dict[str, np.ndarray]:
    r_axis, z_axis, phi, er, ez = load_native_rz(path)
    rz_points = np.asarray(rz_points, dtype=float)
    out = {name: np.empty(rz_points.shape[0], dtype=float) for name in ("phi", "Er", "Ez")}
    for point_index, (r_value, z_value) in enumerate(rz_points):
        if r_value < r_axis[0] or r_value > r_axis[-1] or z_value < z_axis[0] or z_value > z_axis[-1]:
            raise ValueError(f"native RZ point {point_index} is outside axes")
        ru = int(np.searchsorted(r_axis, r_value, side="right"))
        zu = int(np.searchsorted(z_axis, z_value, side="right"))
        r0 = max(0, min(ru - 1, r_axis.size - 2))
        z0 = max(0, min(zu - 1, z_axis.size - 2))
        wr = float((r_value - r_axis[r0]) / (r_axis[r0 + 1] - r_axis[r0]))
        wz = float((z_value - z_axis[z0]) / (z_axis[z0 + 1] - z_axis[z0]))
        for name, values in (("phi", phi), ("Er", er), ("Ez", ez)):
            out[name][point_index] = (
                (1.0 - wr) * (1.0 - wz) * values[r0, z0]
                + wr * (1.0 - wz) * values[r0 + 1, z0]
                + (1.0 - wr) * wz * values[r0, z0 + 1]
                + wr * wz * values[r0 + 1, z0 + 1]
            )
    return out


def rz_annular_metrics(path: Path, rz_points: np.ndarray, vin: float = 1.0, vout: float = 0.0) -> dict[str, float]:
    samples = sample_native_rz(path, rz_points)
    r = rz_points[:, 0]
    phi_ref = vout + (vin - vout) * np.log(0.02 / r) / np.log(0.02 / 0.01)
    er_ref = (vin - vout) / (r * np.log(0.02 / 0.01))
    scalar = scalar_error_metrics(samples["phi"], phi_ref, max(abs(vin - vout), 1e-30))
    observed_e = np.column_stack([samples["Er"], np.zeros_like(er_ref), samples["Ez"]])
    reference_e = np.column_stack([er_ref, np.zeros_like(er_ref), np.zeros_like(er_ref)])
    vector = vector_error_metrics(observed_e, reference_e)
    return {
        "native_phi_nLinf": scalar["phi_nLinf"],
        "native_E_rel_L2": vector["E_rel_L2"],
        "native_Ez_abs_Linf": vector["Ez_abs_Linf"],
    }


def annular_mesh_spec(mesh_size_m: float) -> dict[str, object]:
    spec = annular_cylinder_geometry_spec()
    spec["mesh"]["size_m"] = float(mesh_size_m)  # type: ignore[index]
    return spec


def generated_tet_annular_config_with_grid(manifest: Path, output: Path, vin: float, vout: float, grid: dict[str, list[float]]) -> dict[str, object]:
    config = generated_tet_annular_config(manifest, output, vin, vout, 15, cartesian_box=True)
    config["fieldsolver"]["outputs"][0]["grid"] = grid  # type: ignore[index]
    return config


def mesh_stats(path: Path) -> dict[str, float]:
    try:
        import meshio  # type: ignore
    except ImportError:
        return {"mesh_nodes": float("nan"), "mesh_tetrahedra": float("nan"), "mesh_boundary_triangles": float("nan")}
    mesh = meshio.read(path)
    tetra = 0
    triangles = 0
    for block in mesh.cells:
        if block.type in ("tetra", "tetra10"):
            tetra += len(block.data)
        if block.type in ("triangle", "triangle6"):
            triangles += len(block.data)
    return {"mesh_nodes": float(len(mesh.points)), "mesh_tetrahedra": float(tetra), "mesh_boundary_triangles": float(triangles)}


def mesh_edge_stats(path: Path) -> dict[str, float]:
    try:
        import meshio  # type: ignore
    except ImportError:
        return {}
    mesh = meshio.read(path)
    tets = [block.data[:, :4] for block in mesh.cells if block.type in ("tetra", "tetra10")]
    if not tets:
        return {}
    tet = np.vstack(tets)
    edges: set[tuple[int, int]] = set()
    for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
        pairs = tet[:, [a, b]]
        for i, j in pairs:
            edges.add((int(min(i, j)), int(max(i, j))))
    lengths = np.asarray([np.linalg.norm(mesh.points[i] - mesh.points[j]) for i, j in edges], dtype=float)
    return {
        "mesh_edge_min_m": float(np.min(lengths)),
        "mesh_edge_mean_m": float(np.mean(lengths)),
        "mesh_edge_median_m": float(np.median(lengths)),
        "mesh_edge_p95_m": float(np.percentile(lengths, 95)),
        "mesh_edge_max_m": float(np.max(lengths)),
    }


def coordinate_key(point: np.ndarray | list[float] | tuple[float, float, float]) -> tuple[float, float, float]:
    arr = np.asarray(point, dtype=float)
    return tuple(float(f"{value:.12g}") for value in arr[:3])


def pv08_order_limits(case_id: str) -> tuple[float, float]:
    if case_id == "PV-08.rot_fd_refinement":
        return 1.5, 1.2
    if case_id == "PV-08.rot_fem_refinement":
        return 1.5, 0.8
    if case_id == "PV-08.tet_fem_refinement":
        return 1.3, 0.7
    raise KeyError(f"unknown PV-08 refinement case {case_id}")


def rotational_refinement_points() -> np.ndarray:
    """Return deterministic common-interior RZ points offset from solver nodes."""
    r_fraction = (np.arange(17, dtype=float) + 0.3819660112501051) / 17.0
    z_fraction = (np.arange(19, dtype=float) + 0.4142135623730950) / 19.0
    radii = 0.0105 + 0.0090 * r_fraction
    z_values = 0.0010 + 0.0380 * z_fraction
    return np.asarray([[r, z] for r in radii for z in z_values], dtype=float)


def entirely_node_aligned(points: np.ndarray, r_axis: np.ndarray, z_axis: np.ndarray) -> bool:
    points = np.asarray(points, dtype=float)
    r_matches = np.any(np.isclose(points[:, 0, None], r_axis[None, :], rtol=0.0, atol=1e-12), axis=1)
    z_matches = np.any(np.isclose(points[:, 1, None], z_axis[None, :], rtol=0.0, atol=1e-12), axis=1)
    return bool(np.all(r_matches & z_matches))


def split_pv09_metrics(metrics: dict[str, float]) -> tuple[dict[str, float], dict[str, float]]:
    symmetry_names = {
        "central_field_magnitude",
        "quadrupole_phi_even_x_residual",
        "quadrupole_phi_even_y_residual",
    }
    return (
        {name: value for name, value in metrics.items() if name not in symmetry_names},
        {name: value for name, value in metrics.items() if name in symmetry_names},
    )


def solve_pv09_reference(
    mesh: Path,
    element_order: int,
    boundary_values: dict[str, float],
):
    if element_order not in (1, 2):
        raise ValueError("PV-09 reference supports only P1 or P2")
    return solve_tet_reference(
        load_tet_reference_mesh(mesh), element_order, boundary_values)


def coordinate_matched_errors(candidate_rows: list[dict[str, float | int | str]], reference_rows: list[dict[str, float | int | str]]) -> tuple[dict[str, float], list[dict[str, float | int | str]]]:
    candidate: dict[tuple[float, float, float], dict[str, float | int | str]] = {}
    reference: dict[tuple[float, float, float], dict[str, float | int | str]] = {}
    for label, rows, target in (("candidate", candidate_rows, candidate), ("reference", reference_rows, reference)):
        seen_ids: set[str] = set()
        for row in rows:
            point_id = str(row.get("point_id", ""))
            if point_id in seen_ids:
                raise ValueError(f"{label}: non-unique point_id {point_id}")
            seen_ids.add(point_id)
            key = coordinate_key([float(row["x"]), float(row["y"]), float(row["z"])])
            if key in target:
                raise ValueError(f"{label}: duplicate coordinate {key}")
            target[key] = row
    if set(candidate) != set(reference):
        missing = sorted(set(reference) - set(candidate))[:3]
        extra = sorted(set(candidate) - set(reference))[:3]
        raise ValueError(f"coordinate sets differ; missing={missing}, extra={extra}")
    matched: list[dict[str, float | int | str]] = []
    phi_c: list[float] = []
    phi_r: list[float] = []
    e_c: list[list[float]] = []
    e_r: list[list[float]] = []
    for idx, key in enumerate(sorted(candidate)):
        c = candidate[key]
        r = reference[key]
        row = {
            "point_id": c.get("point_id", idx),
            "x": key[0],
            "y": key[1],
            "z": key[2],
            "phi_icarion": float(c["phi"]),
            "phi_reference": float(r["phi"]),
            "Ex_icarion": float(c["Ex"]),
            "Ey_icarion": float(c["Ey"]),
            "Ez_icarion": float(c["Ez"]),
            "Ex_reference": float(r["Ex"]),
            "Ey_reference": float(r["Ey"]),
            "Ez_reference": float(r["Ez"]),
            "reference_tetrahedron_index": int(r.get("reference_tetrahedron_index", -1)),
        }
        matched.append(row)
        phi_c.append(float(row["phi_icarion"]))
        phi_r.append(float(row["phi_reference"]))
        e_c.append([float(row["Ex_icarion"]), float(row["Ey_icarion"]), float(row["Ez_icarion"])])
        e_r.append([float(row["Ex_reference"]), float(row["Ey_reference"]), float(row["Ez_reference"])])
    phi_c_arr = np.asarray(phi_c)
    phi_r_arr = np.asarray(phi_r)
    e_c_arr = np.asarray(e_c)
    e_r_arr = np.asarray(e_r)
    scalar = scalar_error_metrics(phi_c_arr, phi_r_arr, max(float(np.max(np.abs(phi_r_arr))), 1e-30))
    vector = vector_error_metrics(e_c_arr, e_r_arr)
    diff_e = e_c_arr - e_r_arr
    matched_points = np.asarray([[row["x"], row["y"], row["z"]] for row in matched], dtype=float)
    central_index = int(np.argmin(np.sum(matched_points[:, :2] ** 2, axis=1)))
    metrics = {
        "phi_nLinf": scalar["phi_nLinf"],
        "phi_rel_L2": float(np.sqrt(np.mean((phi_c_arr - phi_r_arr) ** 2)) / max(float(np.sqrt(np.mean(phi_r_arr * phi_r_arr))), 1e-30)),
        "E_rel_L2": vector["E_rel_L2"],
        "Ex_rel_L2": float(np.sqrt(np.mean(diff_e[:, 0] ** 2)) / max(float(np.sqrt(np.mean(e_r_arr[:, 0] ** 2))), 1e-30)),
        "Ey_rel_L2": float(np.sqrt(np.mean(diff_e[:, 1] ** 2)) / max(float(np.sqrt(np.mean(e_r_arr[:, 1] ** 2))), 1e-30)),
        "Ez_rel_L2": float(np.sqrt(np.mean(diff_e[:, 2] ** 2)) / max(float(np.sqrt(np.mean(e_r_arr[:, 2] ** 2))), 1e-30)),
        "Ex_abs_Linf": float(np.max(np.abs(diff_e[:, 0]))),
        "Ey_abs_Linf": float(np.max(np.abs(diff_e[:, 1]))),
        "Ez_abs_Linf": float(np.max(np.abs(diff_e[:, 2]))),
        "E_max_vector_error": float(np.max(np.linalg.norm(diff_e, axis=1))),
        "field_vector_correlation": float(np.dot(e_c_arr.ravel(), e_r_arr.ravel()) / max(float(np.linalg.norm(e_c_arr.ravel()) * np.linalg.norm(e_r_arr.ravel())), 1e-30)),
        "common_valid_point_count": float(len(matched)),
        "central_field_magnitude": float(np.linalg.norm(e_c_arr[central_index])),
        "nonzero_transverse_field_max": float(np.max(np.linalg.norm(e_c_arr[:, :2], axis=1))),
    }
    return metrics, matched


def write_metric_table(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    keys: list[str] = []
    for row in rows:
        for key in row:
            if key not in keys:
                keys.append(key)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_svg_plot(path: Path, rows: list[dict[str, object]], x_key: str, y_keys: list[str], title: str) -> None:
    numeric = []
    for row in rows:
        try:
            x = float(row[x_key])
            ys = {key: float(row[key]) for key in y_keys if key in row and row[key] not in ("", None)}
        except (TypeError, ValueError):
            continue
        if ys and np.isfinite(x) and all(np.isfinite(value) and value > 0.0 for value in ys.values()):
            numeric.append((x, ys))
    if not numeric:
        return
    xs = [item[0] for item in numeric]
    all_y = [value for _x, ys in numeric for value in ys.values()]
    min_x, max_x = min(xs), max(xs)
    min_y, max_y = min(all_y), max(all_y)
    if min_x == max_x:
        min_x *= 0.5
        max_x *= 1.5
    if min_y == max_y:
        min_y *= 0.5
        max_y *= 1.5
    width, height = 720, 420
    left, top, right, bottom = 70, 35, 25, 60

    def sx(x: float) -> float:
        return left + (x - min_x) / (max_x - min_x) * (width - left - right)

    def sy(y: float) -> float:
        ly = np.log10(y)
        lo = np.log10(min_y)
        hi = np.log10(max_y)
        return height - bottom - (ly - lo) / (hi - lo) * (height - top - bottom)

    colors = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e"]
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        f'<text x="{left}" y="24" font-family="sans-serif" font-size="16">{title}</text>',
        f'<line x1="{left}" y1="{height-bottom}" x2="{width-right}" y2="{height-bottom}" stroke="#222"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{height-bottom}" stroke="#222"/>',
        f'<text x="{width/2}" y="{height-18}" font-family="sans-serif" font-size="12">{x_key}</text>',
    ]
    for idx, key in enumerate(y_keys):
        pts = [(sx(x), sy(ys[key])) for x, ys in numeric if key in ys]
        if len(pts) < 2:
            continue
        color = colors[idx % len(colors)]
        point_text = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        lines.append(f'<polyline points="{point_text}" fill="none" stroke="{color}" stroke-width="2"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3" fill="{color}"/>')
        lines.append(f'<text x="{width-right-170}" y="{top + 18 + idx * 18}" font-family="sans-serif" font-size="12" fill="{color}">{key}</text>')
    lines.append("</svg>")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def rz_floating_boundary_stats(path: Path) -> dict[str, float]:
    with h5py.File(path, "r") as handle:
        phi = np.asarray(handle["phi"], dtype=float)
        if phi.ndim != 2 or phi.shape[0] < 1:
            raise ValueError("native RZ phi must have shape (r,z)")
        values = phi[0, :]
    if not np.all(np.isfinite(values)):
        raise ValueError("native RZ floating boundary contains non-finite values")
    return {
        "observed_floating_voltage": float(np.mean(values)),
        "floating_voltage_range": float(np.max(values) - np.min(values)),
        "floating_voltage_std": float(np.std(values)),
    }


def tet_log_floating_voltage_stats(
    path: Path,
    inner_radius_m: float,
    *,
    delta_m: float = 0.002,
    theta_values: tuple[float, ...] | None = None,
    z_values: tuple[float, ...] = (0.004, 0.012, 0.02, 0.028, 0.036),
) -> dict[str, float]:
    if theta_values is None:
        theta_values = tuple(float(item) for item in np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False))
    extrapolated: list[float] = []
    residuals: list[float] = []
    radii = inner_radius_m + delta_m * np.asarray([1.0, 2.0, 3.0], dtype=float)
    log_r = np.log(radii)
    design = np.column_stack([log_r, np.ones_like(log_r)])
    for theta in theta_values:
        for z_value in z_values:
            points = np.asarray([[radius * np.cos(theta), radius * np.sin(theta), z_value] for radius in radii], dtype=float)
            samples = checked_trilinear_sample(path, points)
            phi = samples["phi"]
            if not np.all(np.isfinite(phi)):
                raise ValueError("non-finite samples in Tet floating extrapolation")
            coeff, residual, rank, _singular = np.linalg.lstsq(design, phi, rcond=None)
            if rank < 2:
                raise ValueError("singular logarithmic fit for Tet floating extrapolation")
            fitted = design @ coeff
            residuals.append(float(np.max(np.abs(fitted - phi))))
            extrapolated.append(float(coeff[0] * np.log(inner_radius_m) + coeff[1]))
    values = np.asarray(extrapolated, dtype=float)
    residual_arr = np.asarray(residuals, dtype=float)
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(residual_arr)):
        raise ValueError("non-finite logarithmic extrapolation result")
    return {
        "floating_extrapolation_delta_m": delta_m,
        "floating_fit_residual_max": float(np.max(residual_arr)),
        "observed_floating_voltage": float(np.mean(values)),
        "floating_voltage_range": float(np.max(values) - np.min(values)),
        "floating_voltage_std": float(np.std(values)),
    }


def sign_reversal_metrics(positive: Path, negative: Path, points: np.ndarray) -> dict[str, float]:
    pos = checked_trilinear_sample(positive, points)
    neg = checked_trilinear_sample(negative, points)
    e_sum = np.column_stack([pos["Ex"] + neg["Ex"], pos["Ey"] + neg["Ey"], pos["Ez"] + neg["Ez"]])
    phi_sum = pos["phi"] + neg["phi"]
    return {
        "phi_sign_reversal_max_abs": float(np.max(np.abs(phi_sum))),
        "E_sign_reversal_max_abs": float(np.max(np.linalg.norm(e_sum, axis=1))),
    }


def common_field_comparison_metrics(candidate: Path, reference: Path, vchar: float = 1.0) -> dict[str, float]:
    x, y, z, ex, ey, ez, phi = load_field(candidate)
    xr, yr, zr, exr, eyr, ezr, phir = load_field(reference)
    if not (np.array_equal(x, xr) and np.array_equal(y, yr) and np.array_equal(z, zr)):
        raise ValueError("FieldArray axes differ")
    scalar = scalar_error_metrics(phi, phir, max(abs(vchar), 1e-30))
    vector = vector_error_metrics(field_vectors(ex, ey, ez), field_vectors(exr, eyr, ezr))
    return {
        "phi_nLinf": scalar["phi_nLinf"],
        "E_rel_L2": vector["E_rel_L2"],
        "Ex_abs_Linf": vector["Ex_abs_Linf"],
        "Ey_abs_Linf": vector["Ey_abs_Linf"],
        "Ez_abs_Linf": vector["Ez_abs_Linf"],
        "E_max_vector_error": vector["E_max_vector_error"],
    }


def write_case_metrics(case_dir: Path, result: RunResult) -> None:
    artifacts = dict(result.artifacts or {})
    for path in sorted(case_dir.iterdir() if case_dir.exists() else []):
        if path.is_file() and path.name != "metrics.json":
            artifacts.setdefault(path.name, sha256_file(path))
    write_json(
        case_dir / "metrics.json",
        {
            "case": result.case,
            "status": result.status,
            "reason": result.reason,
            "seconds": result.seconds,
            "metrics": result.metrics,
            "limits": result.limits or {},
            "output": str(result.output),
            "output_sha256": sha256_file(result.output),
            "artifacts": artifacts,
        },
    )


def evaluate_case(
    ctx: PhysicalContext,
    case_id: str,
    case_dir: Path,
    metrics: dict[str, float],
    seconds: float,
    output_name: str | Path = "metrics.json",
    limit_metrics: set[str] | None = None,
    artifact_paths: dict[str, Path | None] | None = None,
) -> RunResult:
    threshold_key = threshold_key_for_case(ctx.thresholds, case_id)
    output_path = Path(output_name)
    if not output_path.is_absolute():
        output_path = case_dir / output_path
    result = evaluate_limits(case_id, output_path, seconds, metrics, as_limits(ctx.thresholds[threshold_key], limit_metrics))
    if artifact_paths:
        result = with_artifacts(result, artifact_paths)
    write_case_metrics(case_dir, result)
    return result


def threshold_key_for_case(thresholds: dict[str, dict[str, Threshold]], case_id: str) -> str:
    if case_id in thresholds:
        return case_id
    parts = case_id.split(".")
    for prefix_len in range(len(parts) - 1, 0, -1):
        wildcard = ".".join(parts[:prefix_len]) + ".*"
        if wildcard in thresholds:
            return wildcard
    family = parts[0]
    if family in thresholds:
        return family
    raise KeyError(f"No thresholds configured for {case_id}")


def parameterized_rotational_plate_config(backend: str, output: Path, v0: float, v1: float, length_m: float, r_nodes: int = 31, z_nodes: int = 61) -> dict[str, object]:
    config = rotational_plate_config(backend, output, r_nodes, z_nodes)
    fs = config["fieldsolver"]
    r_max = 0.01 if length_m < 0.1 else 1.0
    fs["geometry"]["domain"] = {"r_min_m": 0.0, "r_max_m": r_max, "z_min_m": 0.0, "z_max_m": length_m}
    fs["boundaries"][0]["potential_V"] = v0
    fs["boundaries"][1]["potential_V"] = v1
    if length_m < 0.1:
        x_axis = np.linspace(-0.004, 0.004, 5).astype(float).tolist()
        y_axis = np.linspace(-0.004, 0.004, 5).astype(float).tolist()
    else:
        x_axis = np.linspace(0.1, 0.8, 9).astype(float).tolist()
        y_axis = [0.0, 0.2]
    fs["outputs"][0]["grid"] = {
        "x_m": x_axis,
        "y_m": y_axis,
        "z_m": np.linspace(0.1 * length_m, 0.9 * length_m, 17).astype(float).tolist(),
    }
    return config


def parameterized_tet_plate_config(mesh: Path, output: Path, v0: float, v1: float, length_m: float, sample_n: int = 9) -> dict[str, object]:
    config = fem_tet_plate_config(mesh, output, sample_n)
    fs = config["fieldsolver"]
    fs["boundaries"][0]["potential_V"] = v0
    fs["boundaries"][1]["potential_V"] = v1
    fs["outputs"][0]["grid"] = {
        "x_m": np.linspace(0.1, 0.9, sample_n).astype(float).tolist(),
        "y_m": np.linspace(0.1, 0.9, sample_n).astype(float).tolist(),
        "z_m": np.linspace(0.1, 0.9, sample_n).astype(float).tolist(),
    }
    if length_m != 1.0:
        raise ValueError("structured tet helper currently uses a unit-length z domain")
    return config


def generated_cube_geometry_spec() -> dict[str, object]:
    return {
        "fieldsolver_geometry_build_version": "1.0.0",
        "mesh": {"size_m": 0.45, "selector_tolerance_m": 1e-8},
        "objects": [
            {"id": "cube_body", "type": "box", "min_m": [0.0, 0.0, 0.0], "max_m": [1.0, 1.0, 1.0]},
        ],
        "physical_groups": [
            {"id": "pg_surface_bottom", "object": "cube_body", "surface": "z_min", "physical_name": "bottom_plate_surface", "physical_tag": 1},
            {"id": "pg_surface_top", "object": "cube_body", "surface": "z_max", "physical_name": "top_plate_surface", "physical_tag": 2},
            {"id": "pg_surface_sides", "object": "cube_body", "surface": "side", "physical_name": "insulating_side_surfaces", "physical_tag": 3},
            {"id": "pg_volume_gas", "object": "cube_body", "dimension": 3, "physical_name": "drift_gas_volume", "physical_tag": 1},
        ],
        "electrodes": [
            {"id": "bottom", "physical_group": "pg_surface_bottom"},
            {"id": "top", "physical_group": "pg_surface_top"},
            {"id": "sides", "physical_group": "pg_surface_sides"},
        ],
    }


def trajectory_plate_geometry_spec() -> dict[str, object]:
    return {
        "fieldsolver_geometry_build_version": "1.0.0",
        "mesh": {"size_m": 0.004, "selector_tolerance_m": 1e-9},
        "objects": [
            {
                "id": "plate_volume",
                "type": "box",
                "min_m": [-0.005, -0.005, 0.0],
                "max_m": [0.005, 0.005, 0.02],
            },
        ],
        "physical_groups": [
            {"id": "pg_surface_bottom", "object": "plate_volume", "surface": "z_min", "physical_name": "bottom_plate_surface", "physical_tag": 1},
            {"id": "pg_surface_top", "object": "plate_volume", "surface": "z_max", "physical_name": "top_plate_surface", "physical_tag": 2},
            {"id": "pg_surface_sides", "object": "plate_volume", "surface": "side", "physical_name": "insulating_side_surfaces", "physical_tag": 3},
            {"id": "pg_volume_gas", "object": "plate_volume", "dimension": 3, "physical_name": "drift_gas_volume", "physical_tag": 1},
        ],
        "electrodes": [
            {"id": "bottom", "physical_group": "pg_surface_bottom"},
            {"id": "top", "physical_group": "pg_surface_top"},
            {"id": "sides", "physical_group": "pg_surface_sides"},
        ],
    }


def annular_cylinder_geometry_spec() -> dict[str, object]:
    return {
        "fieldsolver_geometry_build_version": "1.0.0",
        "mesh": {"size_m": 0.001, "selector_tolerance_m": 1e-8},
        "objects": [
            {"id": "outer_cylinder", "type": "cylinder", "radius_m": 0.02, "z_min_m": 0.0, "z_max_m": 0.04},
            {"id": "inner_bore", "type": "cylinder", "radius_m": 0.01, "z_min_m": 0.0, "z_max_m": 0.04},
        ],
        "operations": [
            {"id": "vacuum", "type": "difference", "base": "outer_cylinder", "tools": ["inner_bore"]},
        ],
        "physical_groups": [
            {"id": "inner_surface", "object": "vacuum", "surface": "r_min", "physical_name": "inner_conductor_surface", "physical_tag": 1},
            {"id": "outer_surface", "object": "vacuum", "surface": "r_max", "physical_name": "outer_conductor_surface", "physical_tag": 2},
            {"id": "z_min_surface", "object": "vacuum", "surface": "z_min", "physical_name": "z_min_neumann_surface", "physical_tag": 3},
            {"id": "z_max_surface", "object": "vacuum", "surface": "z_max", "physical_name": "z_max_neumann_surface", "physical_tag": 4},
            {"id": "vacuum_volume", "object": "vacuum", "dimension": 3, "physical_name": "vacuum_volume", "physical_tag": 1},
        ],
        "electrodes": [
            {"id": "inner", "physical_group": "inner_surface"},
            {"id": "outer", "physical_group": "outer_surface"},
            {"id": "z_min_face", "physical_group": "z_min_surface"},
            {"id": "z_max_face", "physical_group": "z_max_surface"},
        ],
    }


def parameterized_rotational_annular_config(
    backend: str,
    output: Path,
    vin: float,
    vout: float,
    r_nodes: int,
    z_nodes: int,
    sample_n: int,
    *,
    include_boundary: bool = False,
    cartesian_box: bool = False,
) -> dict[str, object]:
    config = rotational_annular_config(backend, output, r_nodes, z_nodes, sample_n)
    fs = config["fieldsolver"]
    fs["boundaries"][0]["potential_V"] = vin
    fs["boundaries"][1]["potential_V"] = vout
    if cartesian_box:
        fs["outputs"][0]["grid"]["x_m"] = np.linspace(-0.019, 0.019, 39).astype(float).tolist()
        fs["outputs"][0]["grid"]["y_m"] = np.linspace(-0.019, 0.019, 39).astype(float).tolist()
        fs["outputs"][0]["grid"]["z_m"] = np.linspace(0.0, 0.04, 21).astype(float).tolist()
    if include_boundary:
        fs["outputs"][0]["grid"]["x_m"] = np.linspace(0.01, 0.019, sample_n).astype(float).tolist()
    return config


def axisymmetry_metrics_from_field(output: Path, vchar: float = 1.0) -> dict[str, float]:
    x, y, _z, ex, ey, ez, phi = load_field(output)
    xx = x[:, None, None]
    yy = y[None, :, None]
    rr = np.broadcast_to(np.sqrt(xx * xx + yy * yy), phi.shape)
    tangential_numerator = -ex * yy + ey * xx
    tangential = np.divide(tangential_numerator, rr, out=np.zeros_like(phi), where=rr > 0.0)
    field_norm = np.sqrt(ex * ex + ey * ey + ez * ez)
    phi_by_radius = phi.reshape((phi.shape[0], phi.shape[1], -1))
    variance = float(np.max(np.std(phi_by_radius, axis=1)) / max(abs(vchar), 1e-30))
    return {
        "azimuthal_rel_variance": variance,
        "tangential_rel_max": float(np.max(np.abs(tangential)) / max(float(np.max(field_norm)), 1e-30)),
    }


def generated_tet_plate_config(manifest: Path, output: Path, v0: float, v1: float, sample_n: int = 9) -> dict[str, object]:
    return {
        "fieldsolver": {
            "backend": "fem_tet",
            "geometry": {"source": "file", "path": str(manifest)},
            "boundaries": [
                {"target": "bottom", "type": "dirichlet", "potential_V": v0},
                {"target": "top", "type": "dirichlet", "potential_V": v1},
                {"target": "sides", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
            ],
            "outputs": [
                {
                    "id": "runtime",
                    "kind": "cartesian_field_array",
                    "path": str(output),
                    "grid": {
                        "x_m": np.linspace(0.1, 0.9, sample_n).astype(float).tolist(),
                        "y_m": np.linspace(0.1, 0.9, sample_n).astype(float).tolist(),
                        "z_m": np.linspace(0.1, 0.9, sample_n).astype(float).tolist(),
                    },
                }
            ],
        }
    }


def generated_tet_neumann_plate_config(manifest: Path, output: Path, normal_dphi_dn_v_m: float, sample_n: int = 9) -> dict[str, object]:
    return {
        "fieldsolver": {
            "backend": "fem_tet",
            "geometry": {"source": "file", "path": str(manifest)},
            "boundaries": [
                {"target": "bottom", "type": "dirichlet", "potential_V": 0.0},
                {"target": "top", "type": "neumann", "normal_dphi_dn_V_per_m": normal_dphi_dn_v_m},
                {"target": "sides", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
            ],
            "outputs": [
                {
                    "id": "runtime",
                    "kind": "cartesian_field_array",
                    "path": str(output),
                    "grid": {
                        "x_m": np.linspace(0.1, 0.9, sample_n).astype(float).tolist(),
                        "y_m": np.linspace(0.1, 0.9, sample_n).astype(float).tolist(),
                        "z_m": np.linspace(0.1, 0.9, sample_n).astype(float).tolist(),
                    },
                }
            ],
        }
    }


def generated_tet_annular_config(
    manifest: Path,
    output: Path,
    vin: float,
    vout: float,
    sample_n: int = 15,
    *,
    cartesian_box: bool = False,
) -> dict[str, object]:
    x_axis = np.linspace(-0.019, 0.019, 39).astype(float).tolist() if cartesian_box else np.linspace(0.011, 0.019, sample_n).astype(float).tolist()
    y_axis = np.linspace(-0.019, 0.019, 39).astype(float).tolist() if cartesian_box else [0.0, 1e-9]
    return {
        "fieldsolver": {
            "backend": "fem_tet",
            "geometry": {"source": "file", "path": str(manifest)},
            "boundaries": [
                {"target": "inner", "type": "dirichlet", "potential_V": vin},
                {"target": "outer", "type": "dirichlet", "potential_V": vout},
                {"target": "z_min_face", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
                {"target": "z_max_face", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
            ],
            "outputs": [
                {
                    "id": "runtime",
                    "kind": "cartesian_field_array",
                    "path": str(output),
                    "grid": {
                        "x_m": x_axis,
                        "y_m": y_axis,
                        "z_m": np.linspace(0.0, 0.04, 21).astype(float).tolist(),
                    },
                }
            ],
        }
    }


def generated_tet_floating_annular_config(manifest: Path, output: Path, charge_c: float, sample_n: int = 15) -> dict[str, object]:
    config = generated_tet_annular_config(manifest, output, 0.0, 0.0, sample_n, cartesian_box=True)
    fs = config["fieldsolver"]
    fs["boundaries"][0] = {"target": "inner", "type": "floating_potential", "constraint": {"kind": "net_charge_C", "value": charge_c}}
    fs["boundaries"][1] = {"target": "outer", "type": "dirichlet", "potential_V": 0.0}
    return config


def run_real_field_case(
    ctx: PhysicalContext,
    case_dir: Path,
    case_id: str,
    config: dict[str, object],
    output: Path,
    metric_loader: Callable[[Path], dict[str, float]],
    *,
    artifact_paths: dict[str, Path | None] | None = None,
    limit_metrics: set[str] | None = None,
) -> RunResult:
    start = time.perf_counter()
    process, error = run_fieldsolver_config(ctx, case_dir, config, f"{case_id}.json", output)
    seconds = process.seconds if process else time.perf_counter() - start
    run_artifacts = {
        "fieldsolver": ctx.fieldsolver,
        "fieldsolver_config": case_dir / "config" / f"{case_id}.json",
        "fieldsolver_stdout": process.stdout if process else case_dir / "stdout.log",
        "fieldsolver_stderr": process.stderr if process else case_dir / "stderr.log",
        "field_array": output,
    }
    if artifact_paths:
        run_artifacts.update(artifact_paths)
    if error:
        result = failure_result(case_id, output, seconds, error)
        result = with_artifacts(result, run_artifacts)
        write_case_metrics(case_dir, result)
        return result
    try:
        metrics = metric_loader(output)
    except Exception as exc:
        result = failure_result(case_id, output, seconds, f"{case_id}: failed to evaluate FieldArray: {exc}")
        result = with_artifacts(result, run_artifacts)
        write_case_metrics(case_dir, result)
        return result
    return evaluate_case(ctx, case_id, case_dir, metrics, seconds, output, limit_metrics=limit_metrics, artifact_paths=run_artifacts)


def run_pv01(ctx: PhysicalContext, case_dir: Path) -> list[RunResult]:
    missing = required_executable_results(ctx, case_dir, ["PV-01.rot_fd", "PV-01.rot_fem", "PV-01.tet_fem"], fieldsolver=True)
    if missing:
        return missing
    tet_missing = required_executable_results(ctx, case_dir, ["PV-01.tet_fem"], builder=True)
    mesh = case_dir / "mesh" / "builder_parallel_plate_unit.msh"
    manifest = case_dir / "mesh" / "builder_parallel_plate_unit.geometry.json"
    spec_path: Path | None = None
    if not tet_missing:
        builder_process, builder_error, spec_path = run_geometry_builder(ctx, case_dir / "PV-01.tet_fem", generated_cube_geometry_spec(), "parallel_plate.geometry_build.json", mesh, manifest)
        if builder_error:
            result = failure_result("PV-01.tet_fem", manifest, builder_process.seconds if builder_process else 0.0, builder_error)
            result = with_artifacts(result, {"builder": ctx.builder, "geometry_spec": spec_path, "mesh": mesh, "manifest": manifest, "builder_stdout": builder_process.stdout if builder_process else None, "builder_stderr": builder_process.stderr if builder_process else None})
            write_case_metrics(case_dir / "PV-01.tet_fem", result)
            tet_missing = [result]
    cases = [
        ("PV-01.rot_fd", parameterized_rotational_plate_config("rotational_symmetric_fd", case_dir / "field" / "rot_fd.h5", 0.0, 1.0, 1.0)),
        ("PV-01.rot_fem", parameterized_rotational_plate_config("rotational_symmetric_fem", case_dir / "field" / "rot_fem.h5", 0.0, 1.0, 1.0, 19, 41)),
        ("PV-01.tet_fem", generated_tet_plate_config(manifest, case_dir / "field" / "tet_fem.h5", 0.0, 1.0)),
    ]
    results = [
        run_real_field_case(
            ctx,
            case_dir / case_id,
            case_id,
            config,
            Path(config["fieldsolver"]["outputs"][0]["path"]),
            lambda path: plate_metrics_from_field(path, 0.0, 1.0, 1.0),
            artifact_paths={"builder": ctx.builder, "geometry_spec": spec_path, "mesh": mesh, "manifest": manifest, "field_array": Path(config["fieldsolver"]["outputs"][0]["path"]), "builder_stdout": case_dir / "PV-01.tet_fem" / "builder.stdout.log", "builder_stderr": case_dir / "PV-01.tet_fem" / "builder.stderr.log"}
            if case_id == "PV-01.tet_fem"
            else None,
        )
        for case_id, config in cases
        if not (case_id == "PV-01.tet_fem" and tet_missing)
    ]
    return [*results, *tet_missing]


def run_pv02(ctx: PhysicalContext, case_dir: Path) -> list[RunResult]:
    required = ["PV-02.rot_fd"] if ctx.preset == "smoke" else ["PV-02.rot_fd", "PV-02.rot_fem", "PV-02.tet_fem"]
    missing = required_executable_results(ctx, case_dir, required, fieldsolver=True)
    if missing:
        return missing
    points = annular_point_cloud()
    point_cloud = write_point_cloud(case_dir / "annular_release_point_cloud.json", points)
    cases = [
        ("PV-02.rot_fd", parameterized_rotational_annular_config("rotational_symmetric_fd", case_dir / "field" / "rot_fd.h5", 1.0, 0.0, 45, 141, 21, cartesian_box=True)),
    ]
    if ctx.preset == "release":
        cases.append(("PV-02.rot_fem", parameterized_rotational_annular_config("rotational_symmetric_fem", case_dir / "field" / "rot_fem.h5", 1.0, 0.0, 27, 81, 21, cartesian_box=True)))
        builder_missing = required_executable_results(ctx, case_dir, ["PV-02.tet_fem"], builder=True)
        if builder_missing:
            tet_results = builder_missing
        else:
            mesh = case_dir / "mesh" / "annular_coaxial.msh"
            manifest = case_dir / "mesh" / "annular_coaxial.geometry.json"
            builder_process, builder_error, spec_path = run_geometry_builder(ctx, case_dir / "PV-02.tet_fem", annular_cylinder_geometry_spec(), "annular_coaxial.geometry_build.json", mesh, manifest)
            if builder_error:
                result = failure_result("PV-02.tet_fem", manifest, builder_process.seconds if builder_process else 0.0, builder_error)
                result = with_artifacts(result, {"builder": ctx.builder, "geometry_spec": spec_path, "mesh": mesh, "manifest": manifest, "builder_stdout": builder_process.stdout if builder_process else None, "builder_stderr": builder_process.stderr if builder_process else None})
                write_case_metrics(case_dir / "PV-02.tet_fem", result)
                tet_results = [result]
            else:
                tet_config = generated_tet_annular_config(manifest, case_dir / "field" / "tet_fem.h5", 1.0, 0.0, 15, cartesian_box=True)
                tet_results = [
                    run_real_field_case(
                        ctx,
                        case_dir / "PV-02.tet_fem",
                        "PV-02.tet_fem",
                        tet_config,
                        Path(tet_config["fieldsolver"]["outputs"][0]["path"]),
                        lambda path, pts=points: coaxial_metrics_from_samples(path, 0.01, 0.02, 1.0, 0.0, 0.04, pts),
                        artifact_paths={"builder": ctx.builder, "geometry_spec": spec_path, "mesh": mesh, "manifest": manifest, "point_cloud": point_cloud},
                    )
                ]
    else:
        tet_results = []
    results = [
        run_real_field_case(ctx, case_dir / case_id, case_id, config, Path(config["fieldsolver"]["outputs"][0]["path"]), lambda path, pts=points: coaxial_metrics_from_samples(path, 0.01, 0.02, 1.0, 0.0, 0.04, pts), artifact_paths={"point_cloud": point_cloud})
        for case_id, config in cases
    ]
    results.extend(tet_results)
    return results


def not_implemented(case_dir: Path, case_id: str) -> list[RunResult]:
    result = failure_result(case_id, case_dir / "metrics.json", 0.0, "NOT_IMPLEMENTED")
    write_case_metrics(case_dir, result)
    return [result]


def run_pv03(ctx: PhysicalContext, case_dir: Path) -> list[RunResult]:
    missing = required_executable_results(ctx, case_dir, ["PV-03.parallel_plate", "PV-03.coaxial"], fieldsolver=True)
    if missing:
        return missing
    points = annular_point_cloud()
    point_cloud = write_point_cloud(case_dir / "annular_release_point_cloud.json", points)
    results: list[RunResult] = []
    pairs = [
        (
            "PV-03.parallel_plate",
            parameterized_rotational_plate_config("rotational_symmetric_fd", case_dir / "field" / "plate_fd.h5", 0.0, 1.0, 1.0, 41, 81),
            parameterized_rotational_plate_config("rotational_symmetric_fem", case_dir / "field" / "plate_fem.h5", 0.0, 1.0, 1.0, 31, 61),
        ),
        (
            "PV-03.coaxial",
            parameterized_rotational_annular_config("rotational_symmetric_fd", case_dir / "field" / "coaxial_fd.h5", 1.0, 0.0, 45, 141, 21, cartesian_box=True),
            parameterized_rotational_annular_config("rotational_symmetric_fem", case_dir / "field" / "coaxial_fem.h5", 1.0, 0.0, 31, 91, 21, cartesian_box=True),
        ),
    ]
    for case_id, fd_config, fem_config in pairs:
        fd_output = Path(fd_config["fieldsolver"]["outputs"][0]["path"])
        fem_output = Path(fem_config["fieldsolver"]["outputs"][0]["path"])
        fd_result = run_real_field_case(
            ctx,
            case_dir / f"{case_id}.fd",
            f"{case_id}.fd",
            fd_config,
            fd_output,
            lambda path, cid=case_id, pts=points: plate_metrics_from_field(path, 0.0, 1.0, 1.0) if cid.endswith("parallel_plate") else coaxial_metrics_from_samples(path, 0.01, 0.02, 1.0, 0.0, 0.04, pts),
            artifact_paths={"point_cloud": point_cloud} if case_id.endswith("coaxial") else None,
        )
        fem_result = run_real_field_case(
            ctx,
            case_dir / f"{case_id}.fem",
            f"{case_id}.fem",
            fem_config,
            fem_output,
            lambda path, cid=case_id, pts=points: plate_metrics_from_field(path, 0.0, 1.0, 1.0) if cid.endswith("parallel_plate") else coaxial_metrics_from_samples(path, 0.01, 0.02, 1.0, 0.0, 0.04, pts),
            artifact_paths={"point_cloud": point_cloud} if case_id.endswith("coaxial") else None,
        )
        results.extend([fd_result, fem_result])
        if fd_result.status == FAIL or fem_result.status == FAIL:
            result = failure_result(case_id, fem_output, fd_result.seconds + fem_result.seconds, f"{case_id}: analytical backend gate failed; cross-backend comparison not accepted")
            write_case_metrics(case_dir / case_id, result)
            results.append(result)
            continue
        try:
            metrics = (
                common_field_comparison_metrics(fem_output, fd_output, 1.0)
                if case_id.endswith("parallel_plate")
                else common_point_comparison_metrics(fem_output, fd_output, annular_point_cloud(), 1.0)
            )
        except Exception as exc:
            result = failure_result(case_id, fem_output, fd_result.seconds + fem_result.seconds, f"{case_id}: comparison failed: {exc}")
            write_case_metrics(case_dir / case_id, result)
        else:
            result = evaluate_case(
                ctx,
                case_id,
                case_dir / case_id,
                metrics,
                fd_result.seconds + fem_result.seconds,
                fem_output,
                limit_metrics={"phi_nLinf", "E_rel_L2"},
                artifact_paths={"fd_field": fd_output, "fem_field": fem_output, "fieldsolver": ctx.fieldsolver, "point_cloud": point_cloud} if case_id.endswith("coaxial") else {"fd_field": fd_output, "fem_field": fem_output, "fieldsolver": ctx.fieldsolver},
            )
        results.append(result)
    return results


def run_pv04(ctx: PhysicalContext, case_dir: Path) -> list[RunResult]:
    missing = required_executable_results(ctx, case_dir, ["PV-04.rot_fem_vs_tet"], fieldsolver=True, builder=True)
    if missing:
        return missing
    mesh = case_dir / "mesh" / "annular_compare.msh"
    manifest = case_dir / "mesh" / "annular_compare.geometry.json"
    builder_process, builder_error, spec_path = run_geometry_builder(ctx, case_dir / "PV-04.rot_fem_vs_tet", annular_cylinder_geometry_spec(), "annular_compare.geometry_build.json", mesh, manifest)
    if builder_error:
        result = failure_result("PV-04.rot_fem_vs_tet", manifest, builder_process.seconds if builder_process else 0.0, builder_error)
        result = with_artifacts(result, {"builder": ctx.builder, "geometry_spec": spec_path, "mesh": mesh, "manifest": manifest})
        write_case_metrics(case_dir / "PV-04.rot_fem_vs_tet", result)
        return [result]
    points = annular_point_cloud()
    point_cloud = write_point_cloud(case_dir / "annular_release_point_cloud.json", points)
    rot_config = parameterized_rotational_annular_config("rotational_symmetric_fem", case_dir / "field" / "rot_fem.h5", 1.0, 0.0, 31, 91, 21, cartesian_box=True)
    tet_config = generated_tet_annular_config(manifest, case_dir / "field" / "tet_fem.h5", 1.0, 0.0, 21, cartesian_box=True)
    rot_result = run_real_field_case(ctx, case_dir / "PV-04.rot_fem", "PV-04.rot_fem", rot_config, Path(rot_config["fieldsolver"]["outputs"][0]["path"]), lambda path: coaxial_metrics_from_samples(path, 0.01, 0.02, 1.0, 0.0, 0.04, points))
    tet_result = run_real_field_case(ctx, case_dir / "PV-04.tet_fem", "PV-04.tet_fem", tet_config, Path(tet_config["fieldsolver"]["outputs"][0]["path"]), lambda path: coaxial_metrics_from_samples(path, 0.01, 0.02, 1.0, 0.0, 0.04, points), artifact_paths={"builder": ctx.builder, "geometry_spec": spec_path, "mesh": mesh, "manifest": manifest})
    if rot_result.status == FAIL or tet_result.status == FAIL:
        result = failure_result("PV-04.rot_fem_vs_tet", Path(tet_config["fieldsolver"]["outputs"][0]["path"]), rot_result.seconds + tet_result.seconds, "PV-04.rot_fem_vs_tet: analytical backend gate failed; multi-azimuth comparison not accepted")
        write_case_metrics(case_dir / "PV-04.rot_fem_vs_tet", result)
        diagnostics: list[RunResult] = []
        if Path(rot_config["fieldsolver"]["outputs"][0]["path"]).exists() and Path(tet_config["fieldsolver"]["outputs"][0]["path"]).exists():
            try:
                metrics = common_point_comparison_metrics(Path(tet_config["fieldsolver"]["outputs"][0]["path"]), Path(rot_config["fieldsolver"]["outputs"][0]["path"]), points, 1.0)
            except Exception as exc:
                diag = diagnostic_result("PV-04.rot_fem_vs_tet.diagnostic", Path(tet_config["fieldsolver"]["outputs"][0]["path"]), 0.0, {}, f"diagnostic comparison failed: {exc}")
            else:
                diag = diagnostic_result("PV-04.rot_fem_vs_tet.diagnostic", Path(tet_config["fieldsolver"]["outputs"][0]["path"]), 0.0, metrics, "diagnostic only: analytical backend gate failed")
                diag = with_artifacts(diag, {"rot_fem_field": Path(rot_config["fieldsolver"]["outputs"][0]["path"]), "tet_fem_field": Path(tet_config["fieldsolver"]["outputs"][0]["path"]), "mesh": mesh, "manifest": manifest, "point_cloud": point_cloud})
            write_case_metrics(case_dir / "PV-04.rot_fem_vs_tet.diagnostic", diag)
            diagnostics.append(diag)
        return [rot_result, tet_result, result, *diagnostics]
    try:
        metrics = common_point_comparison_metrics(Path(tet_config["fieldsolver"]["outputs"][0]["path"]), Path(rot_config["fieldsolver"]["outputs"][0]["path"]), points, 1.0)
    except Exception as exc:
        result = failure_result("PV-04.rot_fem_vs_tet", Path(tet_config["fieldsolver"]["outputs"][0]["path"]), rot_result.seconds + tet_result.seconds, f"PV-04.rot_fem_vs_tet: comparison failed: {exc}")
        write_case_metrics(case_dir / "PV-04.rot_fem_vs_tet", result)
    else:
        result = evaluate_case(
            ctx,
            "PV-04.rot_fem_vs_tet",
            case_dir / "PV-04.rot_fem_vs_tet",
            metrics,
            rot_result.seconds + tet_result.seconds,
            Path(tet_config["fieldsolver"]["outputs"][0]["path"]),
            limit_metrics={
                "phi_nLinf",
                "E_rel_L2",
                "azimuthal_rel_variance",
                "tangential_rel_max",
                "phi_azimuthal_rel_range",
                "Er_azimuthal_rel_range",
                "Ez_azimuthal_rel_range",
                "Etheta_rel_max",
            },
            artifact_paths={"rot_fem_field": Path(rot_config["fieldsolver"]["outputs"][0]["path"]), "tet_fem_field": Path(tet_config["fieldsolver"]["outputs"][0]["path"]), "mesh": mesh, "manifest": manifest, "point_cloud": point_cloud},
        )
    return [rot_result, tet_result, result]


def neumann_plate_config(output: Path, g: float, backend: str = "rotational_symmetric_fd") -> dict[str, object]:
    return {
        "fieldsolver": {
            "backend": backend,
            "geometry": {
                "source": "inline",
                "type": "rotational_symmetric",
                "domain": {"r_min_m": 0.0, "r_max_m": 0.01, "z_min_m": 0.0, "z_max_m": 0.02},
            },
            "boundaries": [
                {"target": "z_min", "type": "dirichlet", "potential_V": 0.0},
                {"target": "z_max", "type": "neumann", "normal_dphi_dn_V_per_m": g},
                {"target": "r_max", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
            ],
            "outputs": [
                {
                    "id": "runtime",
                    "kind": "cartesian_field_array",
                    "path": str(output),
                    "grid": {
                        "x_m": np.linspace(0.0, 0.004, 5).astype(float).tolist(),
                        "y_m": [-1e-9, 1e-9],
                        "z_m": np.linspace(0.002, 0.018, 17).astype(float).tolist(),
                    },
                }
            ],
            "numerics": {"tolerance": 1e-10, "max_iterations": 50000, "relaxation": 1.7, "grid": {"r_nodes": 31, "z_nodes": 61}},
        }
}


def run_neumann_backend_pair(
    ctx: PhysicalContext,
    case_dir: Path,
    case_id: str,
    configs: dict[str, dict[str, object]],
    outputs: dict[str, Path],
    metric_length_m: float,
    artifact_paths: dict[str, Path | None] | None = None,
) -> list[RunResult]:
    gradients = {"+g": -750.0, "-g": 750.0}
    run_results: dict[str, RunResult] = {}
    for label, config in configs.items():
        subcase_dir = case_dir / f"{case_id}.{label}"
        run_results[label] = run_real_field_case(
            ctx,
            subcase_dir,
            f"{case_id}.{label}",
            config,
            outputs[label],
            lambda path, g=gradients[label]: neumann_metrics_from_field(path, g, metric_length_m),
            limit_metrics={"E_rel_L2", "recovered_normal_derivative_rel_error"},
            artifact_paths=artifact_paths,
        )
    if any(result.status == FAIL for result in run_results.values()):
        return list(run_results.values())
    _x, _y, _z, _ex_pos, _ey_pos, ez_pos, _phi_pos = load_field(outputs["+g"])
    _x, _y, _z, _ex_neg, _ey_neg, ez_neg, _phi_neg = load_field(outputs["-g"])
    metrics = {
        "E_rel_L2": max(run_results["+g"].metrics.get("E_rel_L2", np.inf), run_results["-g"].metrics.get("E_rel_L2", np.inf)),
        "recovered_normal_derivative_rel_error": max(run_results["+g"].metrics.get("recovered_normal_derivative_rel_error", np.inf), run_results["-g"].metrics.get("recovered_normal_derivative_rel_error", np.inf)),
        "sign_reversal_max_abs": float(np.max(np.abs(ez_pos + ez_neg))),
    }
    combined = evaluate_case(
        ctx,
        case_id,
        case_dir / case_id,
        metrics,
        sum(item.seconds for item in run_results.values()),
        artifact_paths={**(artifact_paths or {}), "+g_field": outputs["+g"], "-g_field": outputs["-g"]},
    )
    return [*run_results.values(), combined]


def run_pv05(ctx: PhysicalContext, case_dir: Path) -> list[RunResult]:
    required = ["PV-05.rot_fd"] if ctx.preset == "smoke" else ["PV-05.rot_fd", "PV-05.rot_fem", "PV-05.tet_fem"]
    missing = required_executable_results(ctx, case_dir, required, fieldsolver=True)
    if missing:
        return missing
    results: list[RunResult] = []
    for backend_id, backend in (("PV-05.rot_fd", "rotational_symmetric_fd"), ("PV-05.rot_fem", "rotational_symmetric_fem")):
        if ctx.preset == "smoke" and backend_id != "PV-05.rot_fd":
            continue
        outputs = {"+g": case_dir / "field" / f"{backend_id}.g_pos.h5", "-g": case_dir / "field" / f"{backend_id}.g_neg.h5"}
        configs = {"+g": neumann_plate_config(outputs["+g"], -750.0, backend), "-g": neumann_plate_config(outputs["-g"], 750.0, backend)}
        results.extend(run_neumann_backend_pair(ctx, case_dir, backend_id, configs, outputs, 0.02))
    if ctx.preset == "release":
        builder_missing = required_executable_results(ctx, case_dir, ["PV-05.tet_fem"], builder=True)
        if builder_missing:
            results.extend(builder_missing)
        else:
            mesh = case_dir / "mesh" / "neumann_plate.msh"
            manifest = case_dir / "mesh" / "neumann_plate.geometry.json"
            builder_process, builder_error, spec_path = run_geometry_builder(ctx, case_dir / "PV-05.tet_fem", generated_cube_geometry_spec(), "neumann_plate.geometry_build.json", mesh, manifest)
            artifacts = {"builder": ctx.builder, "geometry_spec": spec_path, "mesh": mesh, "manifest": manifest}
            if builder_error:
                result = failure_result("PV-05.tet_fem", manifest, builder_process.seconds if builder_process else 0.0, builder_error)
                result = with_artifacts(result, artifacts)
                write_case_metrics(case_dir / "PV-05.tet_fem", result)
                results.append(result)
            else:
                outputs = {"+g": case_dir / "field" / "PV-05.tet_fem.g_pos.h5", "-g": case_dir / "field" / "PV-05.tet_fem.g_neg.h5"}
                configs = {"+g": generated_tet_neumann_plate_config(manifest, outputs["+g"], -750.0), "-g": generated_tet_neumann_plate_config(manifest, outputs["-g"], 750.0)}
                results.extend(run_neumann_backend_pair(ctx, case_dir, "PV-05.tet_fem", configs, outputs, 1.0, artifacts))
    return results


def run_pv06(ctx: PhysicalContext, case_dir: Path) -> list[RunResult]:
    required = ["PV-06.floating_q_rot_fd", "PV-06.floating_q_rot_fem", "PV-06.floating_q_tet_fem"]
    missing = required_executable_results(ctx, case_dir, required, fieldsolver=True)
    if missing:
        return missing
    capacitance = 2.0 * np.pi * EPSILON0 * 0.04 / np.log(0.02 / 0.01)
    target_voltage = 0.75
    charge = float(capacitance * target_voltage)
    results: list[RunResult] = []
    points = annular_point_cloud()
    point_cloud = write_point_cloud(case_dir / "annular_release_point_cloud.json", points)

    def floating_metrics(path: Path, expected_voltage: float, voltage_stats: dict[str, float]) -> dict[str, float]:
        metrics = coaxial_metrics_from_samples(path, 0.01, 0.02, expected_voltage, 0.0, 0.04, points)
        metrics.update(voltage_stats)
        observed_voltage = metrics["observed_floating_voltage"]
        metrics["floating_voltage_abs_error"] = abs(observed_voltage - expected_voltage)
        metrics["equipotential_range"] = metrics["floating_voltage_range"] / max(abs(expected_voltage), 1e-30)
        metrics["charge_rel_error"] = max(metrics["charge_rel_error_radius_1"], metrics["charge_rel_error_radius_2"])
        return metrics

    def run_floating_backend(
        case_id: str,
        configs: dict[str, dict[str, object]],
        outputs: dict[str, Path],
        voltage_stats_loader: Callable[[str], dict[str, float]],
        artifacts: dict[str, Path | None] | None = None,
    ) -> list[RunResult]:
        subresults: dict[str, RunResult] = {}
        # Both signed native outputs are mandatory, but the second does not
        # exist during the first solve. Capture this shared evidence afterwards.
        native_artifacts = {key: path for key, path in (artifacts or {}).items()
                            if key in ("+Q_native_rz", "-Q_native_rz")}
        solve_artifacts = {key: path for key, path in (artifacts or {}).items()
                           if key not in native_artifacts}
        for label, sign in (("+Q", 1.0), ("-Q", -1.0)):
            subresults[label] = run_real_field_case(
                ctx,
                case_dir / f"{case_id}.{label}",
                f"{case_id}.{label}",
                configs[label],
                outputs[label],
                lambda path, expected=sign * target_voltage, loader=voltage_stats_loader, key=label: floating_metrics(path, expected, loader(key)),
                limit_metrics={
                    "phi_nLinf",
                    "E_rel_L2",
                    "phi_azimuthal_rel_range",
                    "Er_azimuthal_rel_range",
                    "Ez_azimuthal_rel_range",
                    "Etheta_rel_max",
                    "floating_voltage_abs_error",
                    "equipotential_range",
                    "charge_rel_error_radius_1",
                    "charge_rel_error_radius_2",
                    "charge_radius_consistency",
                    "floating_fit_residual_max",
                },
                artifact_paths=solve_artifacts,
            )
        missing_native = []
        if native_artifacts:
            hashes = artifact_hashes(native_artifacts)
            missing_native = [key for key, value in hashes.items() if value is None]
            for label, result in subresults.items():
                subresults[label] = replace(result, artifacts={**(result.artifacts or {}), **hashes})
                write_case_metrics(case_dir / result.case, subresults[label])
        if missing_native or any(result.status == FAIL for result in subresults.values()):
            diagnostics: list[RunResult] = []
            failed_labels = ", ".join(label for label, result in subresults.items() if result.status == FAIL)
            if missing_native:
                failed_labels += "; missing native artifacts: " + ", ".join(missing_native)
            aggregate = failure_result(case_id, outputs["+Q"], sum(result.seconds for result in subresults.values()), f"{case_id}: signed floating subcase gate failed ({failed_labels})")
            aggregate = with_artifacts(aggregate, {**(artifacts or {}), "+Q_field": outputs["+Q"], "-Q_field": outputs["-Q"]})
            write_case_metrics(case_dir / case_id, aggregate)
            if outputs["+Q"].exists() and outputs["-Q"].exists():
                try:
                    reversal = sign_reversal_metrics(outputs["+Q"], outputs["-Q"], points)
                    q_sum_r1 = subresults["+Q"].metrics.get("charge_recovered_radius_1_C", np.inf) + subresults["-Q"].metrics.get("charge_recovered_radius_1_C", np.inf)
                    q_sum_r2 = subresults["+Q"].metrics.get("charge_recovered_radius_2_C", np.inf) + subresults["-Q"].metrics.get("charge_recovered_radius_2_C", np.inf)
                    metrics = {
                        "charge_sign_reversal_radius_1_abs_C": abs(q_sum_r1),
                        "charge_sign_reversal_radius_2_abs_C": abs(q_sum_r2),
                        "charge_sign_reversal_consistency_C": abs(q_sum_r1 - q_sum_r2),
                        "charge_sign_reversal_abs_C": max(abs(q_sum_r1), abs(q_sum_r2)),
                        **reversal,
                    }
                    diag = diagnostic_result(f"{case_id}.sign_reversal_diagnostic", outputs["+Q"], 0.0, metrics, "diagnostic only: one or both signed floating gates failed")
                    diag = with_artifacts(diag, {**(artifacts or {}), "+Q_field": outputs["+Q"], "-Q_field": outputs["-Q"]})
                except Exception as exc:
                    diag = diagnostic_result(f"{case_id}.sign_reversal_diagnostic", outputs["+Q"], 0.0, {}, f"diagnostic sign-reversal comparison failed: {exc}")
                write_case_metrics(case_dir / f"{case_id}.sign_reversal_diagnostic", diag)
                diagnostics.append(diag)
            return [*subresults.values(), aggregate, *diagnostics]
        reversal = sign_reversal_metrics(outputs["+Q"], outputs["-Q"], points)
        q_sum_r1 = subresults["+Q"].metrics.get("charge_recovered_radius_1_C", np.inf) + subresults["-Q"].metrics.get("charge_recovered_radius_1_C", np.inf)
        q_sum_r2 = subresults["+Q"].metrics.get("charge_recovered_radius_2_C", np.inf) + subresults["-Q"].metrics.get("charge_recovered_radius_2_C", np.inf)
        metrics = {
            "floating_voltage_abs_error": max(subresults["+Q"].metrics.get("floating_voltage_abs_error", np.inf), subresults["-Q"].metrics.get("floating_voltage_abs_error", np.inf)),
            "charge_rel_error": max(subresults["+Q"].metrics.get("charge_rel_error", np.inf), subresults["-Q"].metrics.get("charge_rel_error", np.inf)),
            "charge_rel_error_radius_1": max(subresults["+Q"].metrics.get("charge_rel_error_radius_1", np.inf), subresults["-Q"].metrics.get("charge_rel_error_radius_1", np.inf)),
            "charge_rel_error_radius_2": max(subresults["+Q"].metrics.get("charge_rel_error_radius_2", np.inf), subresults["-Q"].metrics.get("charge_rel_error_radius_2", np.inf)),
            "charge_radius_consistency": max(subresults["+Q"].metrics.get("charge_radius_consistency", np.inf), subresults["-Q"].metrics.get("charge_radius_consistency", np.inf)),
            "equipotential_range": max(subresults["+Q"].metrics.get("equipotential_range", np.inf), subresults["-Q"].metrics.get("equipotential_range", np.inf)),
            "voltage_sign_reversal_abs": abs(
                subresults["+Q"].metrics.get("observed_floating_voltage", target_voltage)
                + subresults["-Q"].metrics.get("observed_floating_voltage", -target_voltage)
            ),
            "charge_sign_reversal_radius_1_abs_C": abs(q_sum_r1),
            "charge_sign_reversal_radius_2_abs_C": abs(q_sum_r2),
            "charge_sign_reversal_consistency_C": abs(q_sum_r1 - q_sum_r2),
            "charge_sign_reversal_abs_C": max(abs(q_sum_r1), abs(q_sum_r2)),
            **reversal,
        }
        combined = evaluate_case(
            ctx,
            case_id,
            case_dir / case_id,
            metrics,
            sum(item.seconds for item in subresults.values()),
            limit_metrics={
                "phi_sign_reversal_max_abs",
                "E_sign_reversal_max_abs",
                "voltage_sign_reversal_abs",
                "charge_sign_reversal_radius_1_abs_C",
                "charge_sign_reversal_radius_2_abs_C",
                "charge_sign_reversal_consistency_C",
            },
            artifact_paths={**(artifacts or {}), "+Q_field": outputs["+Q"], "-Q_field": outputs["-Q"]},
        )
        return [*subresults.values(), combined]

    for case_id, backend, r_nodes, z_nodes in (
        ("PV-06.floating_q_rot_fd", "rotational_symmetric_fd", 45, 141),
        ("PV-06.floating_q_rot_fem", "rotational_symmetric_fem", 31, 91),
    ):
        outputs = {"+Q": case_dir / "field" / f"{case_id}.q_pos.h5", "-Q": case_dir / "field" / f"{case_id}.q_neg.h5"}
        rz_outputs = {"+Q": case_dir / "field" / f"{case_id}.q_pos.rz.h5", "-Q": case_dir / "field" / f"{case_id}.q_neg.rz.h5"}
        configs = {}
        for label, sign in (("+Q", 1.0), ("-Q", -1.0)):
            config = parameterized_rotational_annular_config(backend, outputs[label], 0.0, 0.0, r_nodes, z_nodes, 15, cartesian_box=True)
            config["fieldsolver"]["boundaries"][0] = {"target": "r_min", "type": "floating_potential", "constraint": {"kind": "net_charge_C", "value": sign * charge}}
            config["fieldsolver"]["boundaries"][1] = {"target": "r_max", "type": "dirichlet", "potential_V": 0.0}
            config["fieldsolver"]["outputs"].append({"id": "native_rz", "kind": "rotational_symmetric_rz", "path": str(rz_outputs[label])})
            configs[label] = config
        results.extend(
            run_floating_backend(
                case_id,
                configs,
                outputs,
                lambda label, paths=rz_outputs: rz_floating_boundary_stats(paths[label]),
                {"+Q_native_rz": rz_outputs["+Q"], "-Q_native_rz": rz_outputs["-Q"], "point_cloud": point_cloud},
            )
        )

    builder_missing = required_executable_results(ctx, case_dir, ["PV-06.floating_q_tet_fem"], builder=True)
    if builder_missing:
        results.extend(builder_missing)
    else:
        mesh = case_dir / "mesh" / "floating_annular.msh"
        manifest = case_dir / "mesh" / "floating_annular.geometry.json"
        builder_process, builder_error, spec_path = run_geometry_builder(ctx, case_dir / "PV-06.floating_q_tet_fem", annular_cylinder_geometry_spec(), "floating_annular.geometry_build.json", mesh, manifest)
        artifacts = {"builder": ctx.builder, "geometry_spec": spec_path, "mesh": mesh, "manifest": manifest}
        if builder_error:
            result = failure_result("PV-06.floating_q_tet_fem", manifest, builder_process.seconds if builder_process else 0.0, builder_error)
            result = with_artifacts(result, artifacts)
            write_case_metrics(case_dir / "PV-06.floating_q_tet_fem", result)
            results.append(result)
        else:
            outputs = {"+Q": case_dir / "field" / "PV-06.floating_q_tet_fem.q_pos.h5", "-Q": case_dir / "field" / "PV-06.floating_q_tet_fem.q_neg.h5"}
            configs = {"+Q": generated_tet_floating_annular_config(manifest, outputs["+Q"], charge), "-Q": generated_tet_floating_annular_config(manifest, outputs["-Q"], -charge)}
            results.extend(
                run_floating_backend(
                    "PV-06.floating_q_tet_fem",
                    configs,
                    outputs,
                    lambda label, paths=outputs: tet_log_floating_voltage_stats(paths[label], 0.01),
                    {**artifacts, "point_cloud": point_cloud},
                )
            )
    return results


def tet_superposition_config(mesh: Path, output: Path, bottom_v: float, top_v: float) -> dict[str, object]:
    return parameterized_tet_plate_config(mesh, output, bottom_v, top_v, 1.0, 7)


def fieldarray_mask_and_provenance(path: Path, expected_mesh: Path) -> tuple[np.ndarray, dict[str, str | Path]]:
    with h5py.File(path, "r") as handle:
        mask = np.asarray(handle["valid_mask"])
        missing = [name for name in ("source_backend", "source_mesh_file", "geometry_kind") if name not in handle.attrs]
        if missing:
            raise ValueError(f"{path}: missing required provenance attribute(s): {', '.join(missing)}")
        source_backend = str(handle.attrs["source_backend"])
        source_mesh_file = str(handle.attrs["source_mesh_file"])
        geometry_kind = str(handle.attrs["geometry_kind"])
        if source_backend != "fem_tet":
            raise ValueError(f"{path}: source_backend={source_backend!r}, expected 'fem_tet'")
        if geometry_kind != "imported_mesh":
            raise ValueError(f"{path}: geometry_kind={geometry_kind!r}, expected 'imported_mesh'")
        source_mesh = Path(source_mesh_file)
        if not source_mesh.is_absolute():
            source_mesh = (path.parent / source_mesh).resolve()
        if sha256_file(source_mesh) != sha256_file(expected_mesh):
            raise ValueError(f"{path}: source_mesh_file does not resolve to expected mesh {expected_mesh}")
        provenance = {
            "source_backend": source_backend,
            "source_mesh_file": source_mesh,
            "geometry_kind": geometry_kind,
        }
    return mask, provenance


def write_pv07_ion_cloud(path: Path) -> None:
    write_json(
        path,
        {
            "ions": [
                {
                    "species": PV10_SPECIES,
                    "pos": [0.5, 0.5, 0.5],
                    "vel": [0.0, 0.0, 0.0],
                    "birth_time": 0.0,
                }
            ]
        },
    )


def pv07_runtime_config(output_dir: Path, trajectory_name: str, ion_cloud: Path, terms: list[tuple[Path, float]]) -> dict[str, object]:
    return {
        "simulation": {
            "total_time_s": 5e-7,
            "dt_s": 1e-7,
            "write_interval": 1,
            "integrator": "RK4",
            "enable_gpu": False,
            "enable_openmp": False,
            "rng_seed": 42,
        },
        "physics": {
            "collision_model": "NoCollisions",
            "enable_reactions": False,
            "enable_space_charge": False,
        },
        "output": {
            "folder": str(output_dir),
            "trajectory_file": trajectory_name,
            "print_progress": False,
        },
        "ions": {"from_file": str(ion_cloud)},
        "species_database": str(ROOT / "data" / "species_database_v1.json"),
        "domains": [
            {
                "name": "cube_region",
                "instrument": "IMS",
                "geometry": {"origin_m": [0.0, 0.0, 0.0], "length_m": 1.0, "radius_m": 1.0},
                "env": {
                    "temperature_K": 300.0,
                    "pressure_Pa": 1.0,
                    "gas_species": "N2",
                    "gas_velocity_m_s": [0.0, 0.0, 0.0],
                },
                "fields": {
                    "field_array_terms": [
                        {
                            "file": str(path),
                            "scale_type": "Constant",
                            "constant_V": scale,
                            "outside_grid_policy": "error",
                        }
                        for path, scale in terms
                    ]
                },
            }
        ],
    }


def run_pv07(ctx: PhysicalContext, case_dir: Path) -> list[RunResult]:
    missing = required_executable_results(ctx, case_dir, ["PV-07.tet_fem", "PV-07.runtime_composition"], fieldsolver=True, icarion_main=True)
    if missing:
        return missing
    mesh = case_dir / "mesh" / "superposition_unit.msh"
    write_structured_tet_mesh(mesh, 8)
    configs = {
        "A": tet_superposition_config(mesh, case_dir / "field" / "basis_A.h5", 1.0, 0.0),
        "B": tet_superposition_config(mesh, case_dir / "field" / "basis_B.h5", 0.0, 1.0),
        "C": tet_superposition_config(mesh, case_dir / "field" / "direct_C.h5", 2.3, -0.7),
    }
    results = [
        run_real_field_case(
            ctx,
            case_dir / f"PV-07.solve_{label}",
            f"PV-07.solve_{label}",
            config,
            Path(config["fieldsolver"]["outputs"][0]["path"]),
            lambda path: plate_metrics_from_field(path, config["fieldsolver"]["boundaries"][0]["potential_V"], config["fieldsolver"]["boundaries"][1]["potential_V"], 1.0),
            limit_metrics={"phi_nLinf", "E_rel_L2"},
        )
        for label, config in configs.items()
    ]
    if any(result.status == FAIL for result in results):
        return results
    arrays = {label: load_field(Path(config["fieldsolver"]["outputs"][0]["path"])) for label, config in configs.items()}
    x_c, y_c, z_c, ex_c, ey_c, ez_c, phi_c = arrays["C"]
    x_a, y_a, z_a, ex_a, ey_a, ez_a, phi_a = arrays["A"]
    x_b, y_b, z_b, ex_b, ey_b, ez_b, phi_b = arrays["B"]
    if not (np.array_equal(x_c, x_a) and np.array_equal(x_c, x_b) and np.array_equal(y_c, y_a) and np.array_equal(y_c, y_b) and np.array_equal(z_c, z_a) and np.array_equal(z_c, z_b)):
        result = failure_result("PV-07.tet_fem", case_dir / "PV-07.tet_fem" / "metrics.json", sum(item.seconds for item in results), "PV-07.tet_fem: output axes differ across solves")
        write_case_metrics(case_dir / "PV-07.tet_fem", result)
        return [*results, result]
    try:
        masks = {label: fieldarray_mask_and_provenance(Path(config["fieldsolver"]["outputs"][0]["path"]), mesh) for label, config in configs.items()}
    except Exception as exc:
        result = failure_result("PV-07.tet_fem", case_dir / "PV-07.tet_fem" / "metrics.json", sum(item.seconds for item in results), f"PV-07.tet_fem: provenance validation failed: {exc}")
        write_case_metrics(case_dir / "PV-07.tet_fem", result)
        return [*results, result]
    if not (np.array_equal(masks["C"][0], masks["A"][0]) and np.array_equal(masks["C"][0], masks["B"][0])):
        result = failure_result("PV-07.tet_fem", case_dir / "PV-07.tet_fem" / "metrics.json", sum(item.seconds for item in results), "PV-07.tet_fem: valid masks differ across solves")
        write_case_metrics(case_dir / "PV-07.tet_fem", result)
        return [*results, result]
    phi_ref = 2.3 * phi_a - 0.7 * phi_b
    e_ref = field_vectors(2.3 * ex_a - 0.7 * ex_b, 2.3 * ey_a - 0.7 * ey_b, 2.3 * ez_a - 0.7 * ez_b)
    scalar = scalar_error_metrics(phi_c, phi_ref)
    vector = vector_error_metrics(field_vectors(ex_c, ey_c, ez_c), e_ref)
    metrics = {"phi_nLinf": scalar["phi_nLinf"], "E_rel_L2": vector["E_rel_L2"]}
    comparison = evaluate_case(
        ctx,
        "PV-07.tet_fem",
        case_dir / "PV-07.tet_fem",
        metrics,
        sum(item.seconds for item in results),
        limit_metrics={"phi_nLinf", "E_rel_L2"},
        artifact_paths={
            "mesh": mesh,
            "basis_A": Path(configs["A"]["fieldsolver"]["outputs"][0]["path"]),
            "basis_B": Path(configs["B"]["fieldsolver"]["outputs"][0]["path"]),
            "direct_C": Path(configs["C"]["fieldsolver"]["outputs"][0]["path"]),
        },
    )

    ion_cloud = case_dir / "runtime" / "pv07_ion_cloud.json"
    write_pv07_ion_cloud(ion_cloud)
    scale_b = -0.6 if ctx.pv07_negative_control == "wrong_runtime_scale" else -0.7
    composed_dir = case_dir / "runtime" / "pv07_composed_output"
    direct_dir = case_dir / "runtime" / "pv07_direct_output"
    composed_traj = composed_dir / "trajectory.h5"
    direct_traj = direct_dir / "trajectory.h5"
    composed_config = pv07_runtime_config(
        composed_dir,
        "trajectory.h5",
        ion_cloud,
        [(Path(configs["A"]["fieldsolver"]["outputs"][0]["path"]), 2.3), (Path(configs["B"]["fieldsolver"]["outputs"][0]["path"]), scale_b)],
    )
    direct_config = pv07_runtime_config(
        direct_dir,
        "trajectory.h5",
        ion_cloud,
        [(Path(configs["C"]["fieldsolver"]["outputs"][0]["path"]), 1.0)],
    )
    composed_process, composed_error = run_runtime_config(ctx, case_dir / "PV-07.runtime_composed", composed_config, "runtime_composed.json", composed_traj)
    if composed_error:
        runtime_result = failure_result("PV-07.runtime_composition", composed_traj, composed_process.seconds if composed_process else 0.0, composed_error)
        runtime_result = with_artifacts(runtime_result, {"icarion_main": ctx.icarion_main, "runtime_config": case_dir / "PV-07.runtime_composed" / "runtime" / "runtime_composed.json", "runtime_stdout": composed_process.stdout if composed_process else None, "runtime_stderr": composed_process.stderr if composed_process else None})
        write_case_metrics(case_dir / "PV-07.runtime_composition", runtime_result)
        return [*results, comparison, runtime_result]
    direct_process, direct_error = run_runtime_config(ctx, case_dir / "PV-07.runtime_direct", direct_config, "runtime_direct.json", direct_traj)
    if direct_error:
        runtime_result = failure_result("PV-07.runtime_composition", direct_traj, direct_process.seconds if direct_process else 0.0, direct_error)
        runtime_result = with_artifacts(runtime_result, {"icarion_main": ctx.icarion_main, "runtime_config": case_dir / "PV-07.runtime_direct" / "runtime" / "runtime_direct.json", "runtime_stdout": direct_process.stdout if direct_process else None, "runtime_stderr": direct_process.stderr if direct_process else None})
        write_case_metrics(case_dir / "PV-07.runtime_composition", runtime_result)
        return [*results, comparison, runtime_result]
    try:
        runtime_metrics = compare_trajectories(load_trajectory_hdf5(direct_traj), load_trajectory_hdf5(composed_traj))
        runtime_metrics = {
            "runtime_composition_max_position_difference_m": runtime_metrics["max_position_difference_m"],
            "runtime_composition_max_velocity_difference_m_s": runtime_metrics["max_velocity_difference_m_s"],
            "runtime_scale_A": 2.3,
            "runtime_scale_B": scale_b,
        }
    except Exception as exc:
        runtime_result = failure_result("PV-07.runtime_composition", composed_traj, 0.0, f"PV-07.runtime_composition: trajectory comparison failed: {exc}")
        write_case_metrics(case_dir / "PV-07.runtime_composition", runtime_result)
        return [*results, comparison, runtime_result]
    runtime_result = evaluate_case(
        ctx,
        "PV-07.runtime_composition",
        case_dir / "PV-07.runtime_composition",
        runtime_metrics,
        (composed_process.seconds if composed_process else 0.0) + (direct_process.seconds if direct_process else 0.0),
        composed_traj,
        limit_metrics={"runtime_composition_max_position_difference_m", "runtime_composition_max_velocity_difference_m_s"},
        artifact_paths={
            "icarion_main": ctx.icarion_main,
            "basis_A": Path(configs["A"]["fieldsolver"]["outputs"][0]["path"]),
            "basis_B": Path(configs["B"]["fieldsolver"]["outputs"][0]["path"]),
            "direct_C": Path(configs["C"]["fieldsolver"]["outputs"][0]["path"]),
            "composed_runtime_config": case_dir / "PV-07.runtime_composed" / "runtime" / "runtime_composed.json",
            "direct_runtime_config": case_dir / "PV-07.runtime_direct" / "runtime" / "runtime_direct.json",
            "composed_trajectory": composed_traj,
            "direct_trajectory": direct_traj,
            "composed_stdout": composed_process.stdout if composed_process else None,
            "composed_stderr": composed_process.stderr if composed_process else None,
            "direct_stdout": direct_process.stdout if direct_process else None,
            "direct_stderr": direct_process.stderr if direct_process else None,
        },
    )
    return [*results, comparison, runtime_result]


def run_pv08(ctx: PhysicalContext, case_dir: Path) -> list[RunResult]:
    required = ["PV-08.rot_fd_refinement", "PV-08.rot_fem_refinement"]
    if ctx.pv08_mode == "all":
        required.append("PV-08.tet_fem_refinement")
    missing = required_executable_results(ctx, case_dir, required, fieldsolver=True, builder=ctx.pv08_mode == "all")
    if missing:
        return missing
    points = annular_point_cloud()
    point_cloud = write_point_cloud(case_dir / "annular_release_point_cloud.json", points)
    rz_points = rotational_refinement_points()
    results: list[RunResult] = []

    def analytical_metrics(path: Path) -> dict[str, float]:
        return coaxial_metrics_from_samples(path, 0.01, 0.02, 1.0, 0.0, 0.04, points)

    def refinement_result(
        case_id: str,
        level_rows: list[dict[str, object]],
        output: Path,
        seconds: float,
        artifacts: dict[str, Path | None],
        *,
        potential_key: str = "phi_nLinf",
        field_key: str = "E_rel_L2",
        potential_order_limit: float = 1.3,
        field_order_limit: float = 0.7,
        finest_accuracy_limits: dict[str, float] | None = None,
    ) -> RunResult:
        rows = sorted([row for row in level_rows if potential_key in row and field_key in row], key=lambda item: float(item["h_m"]), reverse=True)
        if len(rows) < 3:
            result = failure_result(case_id, output, seconds, f"{case_id}: fewer than three successful refinement levels produced metrics")
            result = with_artifacts(result, artifacts)
            write_case_metrics(case_dir / case_id, result)
            return result
        phi_errors = [float(row[potential_key]) for row in rows]
        field_errors = [float(row[field_key]) for row in rows]
        h_values = [float(row["h_m"]) for row in rows]
        phi_orders = observed_order(phi_errors, h_values)
        field_orders = observed_order(field_errors, h_values)
        phi_order_fit, phi_order_r2 = observed_order_fit(phi_errors, h_values)
        field_order_fit, field_order_r2 = observed_order_fit(field_errors, h_values)
        finest = rows[-1]
        potential_r2_limit = ctx.thresholds["PV-08"]["potential_order_fit_r_squared"].limit
        field_r2_limit = ctx.thresholds["PV-08"]["field_order_fit_r_squared"].limit
        convergence_order_pass = float(
            phi_order_fit >= potential_order_limit
            and field_order_fit >= field_order_limit
            and phi_order_r2 >= potential_r2_limit
            and field_order_r2 >= field_r2_limit
        )
        monotonicity_pass = float(all(a >= b for a, b in zip(phi_errors, phi_errors[1:])) and all(a >= b for a, b in zip(field_errors, field_errors[1:])))
        finest_accuracy_pass = 1.0
        if finest_accuracy_limits:
            for metric, limit in finest_accuracy_limits.items():
                if metric not in finest or float(finest[metric]) > limit:
                    finest_accuracy_pass = 0.0
                    break
        metrics = {
            "potential_observed_order": phi_order_fit,
            "field_observed_order": field_order_fit,
            "potential_order_fit_r_squared": phi_order_r2,
            "field_order_fit_r_squared": field_order_r2,
            "usable_level_count": float(len(rows)),
            "potential_finest_error": phi_errors[-1],
            "field_finest_error": field_errors[-1],
            "potential_monotone": 1.0 if all(a >= b for a, b in zip(phi_errors, phi_errors[1:])) else 0.0,
            "field_monotone": 1.0 if all(a >= b for a, b in zip(field_errors, field_errors[1:])) else 0.0,
            "convergence_order_pass": convergence_order_pass,
            "monotonicity_pass": monotonicity_pass,
            "finest_level_release_accuracy_pass": finest_accuracy_pass,
        }
        for index, value in enumerate(phi_orders, start=1):
            metrics[f"potential_adjacent_order_{index}"] = float(value)
        for index, value in enumerate(field_orders, start=1):
            metrics[f"field_adjacent_order_{index}"] = float(value)
        result = evaluate_limits(
            case_id,
            output,
            seconds,
            metrics,
            (
                MetricLimit("potential_observed_order", potential_order_limit, "min"),
                MetricLimit("field_observed_order", field_order_limit, "min"),
                MetricLimit("potential_order_fit_r_squared", potential_r2_limit, "min"),
                MetricLimit("field_order_fit_r_squared", field_r2_limit, "min"),
                MetricLimit("usable_level_count", 3.0, "min"),
                MetricLimit("convergence_order_pass", 1.0, "equal"),
                MetricLimit("monotonicity_pass", 1.0, "equal"),
                MetricLimit("finest_level_release_accuracy_pass", 1.0, "equal"),
            ),
        )
        result = with_artifacts(result, artifacts)
        write_case_metrics(case_dir / case_id, result)
        return result

    for case_id, backend, levels in (
        (
            "PV-08.rot_fd_refinement",
            "rotational_symmetric_fd",
            [
                ("coarse", 25, 81),
                ("medium", 33, 101),
                ("base", 45, 141),
                ("fine", 65, 201),
            ],
        ),
        (
            "PV-08.rot_fem_refinement",
            "rotational_symmetric_fem",
            [
                ("coarse", 19, 61),
                ("medium", 25, 71),
                ("base", 31, 91),
                ("fine", 41, 121),
            ],
        ),
    ):
        order_limits = pv08_order_limits(case_id)
        rows: list[dict[str, object]] = []
        artifacts: dict[str, Path | None] = {"point_cloud": point_cloud}
        total_seconds = 0.0
        for label, r_nodes, z_nodes in levels:
            if entirely_node_aligned(
                rz_points,
                np.linspace(0.01, 0.02, r_nodes),
                np.linspace(0.0, 0.04, z_nodes),
            ):
                raise AssertionError(f"{case_id}.{label}: rotational evaluation points are entirely node-aligned")
            output = case_dir / "field" / f"{case_id}.{label}.h5"
            rz_output = case_dir / "field" / f"{case_id}.{label}.rz.h5"
            config = parameterized_rotational_annular_config(backend, output, 1.0, 0.0, r_nodes, z_nodes, 21, cartesian_box=True)
            config["fieldsolver"]["outputs"][0]["grid"] = annular_output_grid(0.001)
            config["fieldsolver"]["outputs"].append({"id": "native_rz", "kind": "rotational_symmetric_rz", "path": str(rz_output)})
            result = run_real_field_case(
                ctx,
                case_dir / f"{case_id}.{label}",
                f"{case_id}.{label}",
                config,
                output,
                analytical_metrics,
                artifact_paths={"point_cloud": point_cloud},
                limit_metrics=set(),
            )
            total_seconds += result.seconds
            results.append(result)
            native_metrics = rz_annular_metrics(rz_output, rz_points) if rz_output.exists() else {}
            row = {"level": label, "h_m": 0.04 / float(max(z_nodes - 1, 1)), "r_nodes": r_nodes, "z_nodes": z_nodes, "seconds": result.seconds, **native_metrics, **{f"cartesian_{key}": value for key, value in result.metrics.items()}, **result.metrics}
            rows.append(row)
            artifacts[f"{label}_field"] = output
            artifacts[f"{label}_native_rz"] = rz_output
        table = case_dir / case_id / "convergence_table.csv"
        plot = case_dir / case_id / "convergence_plot.svg"
        write_metric_table(table, rows)
        write_svg_plot(plot, rows, "h_m", ["phi_nLinf", "E_rel_L2", "charge_rel_error_radius_1", "charge_rel_error_radius_2"], case_id)
        result = refinement_result(
            case_id,
            rows,
            table,
            total_seconds,
            {**artifacts, "convergence_table": table, "convergence_plot": plot},
            potential_key="native_phi_nLinf",
            field_key="native_E_rel_L2",
            potential_order_limit=order_limits[0],
            field_order_limit=order_limits[1],
            finest_accuracy_limits={"native_phi_nLinf": 0.005, "native_E_rel_L2": 0.015},
        )
        results.append(result)

    if ctx.pv08_mode == "rotational-only":
        return results

    mesh = case_dir / "mesh" / "annular_output_grid_1mm.msh"
    manifest = case_dir / "mesh" / "annular_output_grid_1mm.geometry.json"
    builder_process, builder_error, spec_path = run_geometry_builder(ctx, case_dir / "PV-08.tet_output_grid", annular_mesh_spec(0.001), "annular_output_grid_1mm.geometry_build.json", mesh, manifest)
    if builder_error:
        result = failure_result("PV-08.tet_output_grid", manifest, builder_process.seconds if builder_process else 0.0, builder_error)
        write_case_metrics(case_dir / "PV-08.tet_output_grid", result)
        results.append(result)
    else:
        outputs = {
            "grid_1p00mm": case_dir / "field" / "tet_output_grid_1p00mm.h5",
            "grid_0p50mm": case_dir / "field" / "tet_output_grid_0p50mm.h5",
            "grid_0p25mm": case_dir / "field" / "tet_output_grid_0p25mm.h5",
        }
        config = generated_tet_annular_config_with_grid(manifest, outputs["grid_1p00mm"], 1.0, 0.0, annular_output_grid(0.001))
        config["fieldsolver"]["outputs"] = [
            {"id": label, "kind": "cartesian_field_array", "path": str(path), "grid": annular_output_grid(spacing)}
            for label, path, spacing in (
                ("grid_1p00mm", outputs["grid_1p00mm"], 0.001),
                ("grid_0p50mm", outputs["grid_0p50mm"], 0.0005),
            )
        ]
        process, error = run_fieldsolver_config(ctx, case_dir / "PV-08.tet_output_grid", config, "PV-08.tet_output_grid.json", outputs["grid_1p00mm"])
        rows = []
        if error:
            result = failure_result("PV-08.tet_output_grid", outputs["grid_1p00mm"], process.seconds if process else 0.0, error)
            write_case_metrics(case_dir / "PV-08.tet_output_grid", result)
            results.append(result)
        else:
            for label, output, spacing in (
                ("grid_1p00mm", outputs["grid_1p00mm"], 0.001),
                ("grid_0p50mm", outputs["grid_0p50mm"], 0.0005),
            ):
                metrics = analytical_metrics(output)
                row = {"level": label, "output_spacing_m": spacing, "solve_and_sampling_seconds": process.seconds if process else 0.0, **mesh_stats(mesh), **metrics}
                rows.append(row)
                diag = diagnostic_result(f"PV-08.tet_output_grid.{label}", output, 0.0, metrics, "diagnostic only: fixed 1.0-mm mesh, varied Cartesian output grid")
                diag = with_artifacts(diag, {"field": output, "mesh": mesh, "manifest": manifest, "geometry_spec": spec_path, "point_cloud": point_cloud})
                write_case_metrics(case_dir / f"PV-08.tet_output_grid.{label}", diag)
                results.append(diag)
            rows.append({"level": "grid_0p25mm", "output_spacing_m": 0.00025, "status": "not_run", "reason": "not computationally practical in the release campaign: prior solve-once/sample-many attempt exceeded 600 s after producing 1.00-mm and 0.50-mm outputs"})
            table = case_dir / "PV-08.tet_output_grid" / "output_grid_refinement_table.csv"
            plot = case_dir / "PV-08.tet_output_grid" / "output_grid_refinement_plot.svg"
            write_metric_table(table, rows)
            write_svg_plot(plot, rows, "output_spacing_m", ["phi_nLinf", "E_rel_L2", "Er_azimuthal_rel_range", "Ez_azimuthal_abs_range", "Etheta_rel_max"], "Tet output-grid refinement at fixed mesh")
            summary = diagnostic_result("PV-08.tet_output_grid", table, process.seconds if process else 0.0, {"direct_solved_field_sampling_available": 0.0}, "diagnostic only: ISolvedField exposes sample_cartesian grids, not arbitrary point sampling")
            summary = with_artifacts(summary, {"table": table, "plot": plot, "mesh": mesh, "manifest": manifest, "geometry_spec": spec_path})
            write_case_metrics(case_dir / "PV-08.tet_output_grid", summary)
            results.append(summary)

    rows = []
    artifacts: dict[str, Path | None] = {"point_cloud": point_cloud}
    total_seconds = 0.0
    exact_grid = exact_point_annular_grid(points)
    tet_levels = [("mesh_2p00mm", 0.002), ("mesh_1p50mm", 0.0015), ("mesh_1p00mm", 0.001), ("mesh_0p75mm", 0.00075), ("mesh_0p50mm", 0.0005)]
    for label, mesh_size in tet_levels:
        mesh = case_dir / "mesh" / f"annular_{label}.msh"
        manifest = case_dir / "mesh" / f"annular_{label}.geometry.json"
        builder_process, builder_error, spec_path = run_geometry_builder(ctx, case_dir / f"PV-08.tet_fem_refinement.{label}", annular_mesh_spec(mesh_size), f"annular_{label}.geometry_build.json", mesh, manifest)
        if builder_error:
            result = failure_result(f"PV-08.tet_fem_refinement.{label}", manifest, builder_process.seconds if builder_process else 0.0, builder_error)
            write_case_metrics(case_dir / f"PV-08.tet_fem_refinement.{label}", result)
            results.append(result)
            continue
        output = case_dir / "field" / f"tet_refinement_{label}.exact.h5"
        runtime_output = case_dir / "field" / f"tet_refinement_{label}.runtime.h5"
        config = generated_tet_annular_config_with_grid(manifest, output, 1.0, 0.0, exact_grid)
        config["fieldsolver"]["outputs"] = [
            {"id": "exact_validation", "kind": "cartesian_field_array", "path": str(output), "grid": exact_grid},
            {"id": "runtime_regular", "kind": "cartesian_field_array", "path": str(runtime_output), "grid": annular_output_grid(0.001)},
        ]
        result = run_real_field_case(
            ctx,
            case_dir / f"PV-08.tet_fem_refinement.{label}",
            f"PV-08.tet_fem_refinement.{label}",
            config,
            output,
            analytical_metrics,
            artifact_paths={"mesh": mesh, "manifest": manifest, "geometry_spec": spec_path, "point_cloud": point_cloud},
            limit_metrics=set(),
        )
        total_seconds += result.seconds
        results.append(result)
        runtime_metrics = analytical_metrics(runtime_output) if runtime_output.exists() else {}
        edge_metrics = mesh_edge_stats(mesh)
        row = {
            "level": label,
            "h_m": edge_metrics["mesh_edge_median_m"],
            "requested_mesh_size_m": mesh_size,
            "seconds": result.seconds,
            **mesh_stats(mesh),
            **edge_metrics,
            **{f"exact_{key}": value for key, value in result.metrics.items()},
            **{f"runtime_{key}": value for key, value in runtime_metrics.items()},
            **result.metrics,
        }
        rows.append(row)
        artifacts[f"{label}_field"] = output
        artifacts[f"{label}_runtime_field"] = runtime_output
        artifacts[f"{label}_mesh"] = mesh
        artifacts[f"{label}_manifest"] = manifest
    if len(rows) >= 3:
        table = case_dir / "PV-08.tet_fem_refinement" / "mesh_refinement_table.csv"
        plot = case_dir / "PV-08.tet_fem_refinement" / "mesh_refinement_plot.svg"
        write_metric_table(table, rows)
        write_svg_plot(plot, rows, "h_m", ["phi_nLinf", "E_rel_L2", "Er_azimuthal_rel_range", "Ez_azimuthal_abs_range", "Etheta_rel_max"], "Tet mesh refinement at fixed 0.5-mm output grid")
        result = refinement_result(
            "PV-08.tet_fem_refinement",
            rows,
            table,
            total_seconds,
            {**artifacts, "mesh_refinement_table": table, "mesh_refinement_plot": plot},
            potential_key="exact_phi_nLinf",
            field_key="exact_E_rel_L2",
            potential_order_limit=1.3,
            field_order_limit=0.7,
            finest_accuracy_limits={
                "exact_phi_nLinf": 0.005,
                "exact_E_rel_L2": 0.015,
                "exact_Er_azimuthal_rel_range": 0.01,
                "exact_Etheta_rel_max": 0.01,
                "exact_Ez_azimuthal_rel_range": 0.01,
            },
        )
        results.append(result)
    return results


def run_pv09(ctx: PhysicalContext, case_dir: Path) -> list[RunResult]:
    start = time.perf_counter()
    if ctx.reference_solver == "off":
        result = failure_result("PV-09", case_dir / "metrics.json", time.perf_counter() - start, "PV-09: independent reference solver disabled")
        write_case_metrics(case_dir, result)
        return [result]
    try:
        require_module("skfem", "PV-09 independent FEM comparison")
        require_module("meshio", "PV-09 independent FEM comparison")
        require_module("scipy", "PV-09 independent FEM comparison")
    except RuntimeError as exc:
        result = failure_result("PV-09", case_dir / "metrics.json", time.perf_counter() - start, str(exc))
        write_case_metrics(case_dir, result)
        return [result]
    missing = required_executable_results(ctx, case_dir, ["PV-09.independent_fem"], fieldsolver=True, builder=True)
    if missing:
        return missing

    try:
        import importlib.metadata

        import meshio  # type: ignore
        import scipy  # type: ignore
        from skfem import Basis, ElementTetP1, MeshTet, asm, condense, solve  # type: ignore
        from skfem.models.poisson import laplace  # type: ignore
    except Exception as exc:
        result = failure_result("PV-09.independent_fem", case_dir / "metrics.json", time.perf_counter() - start, f"PV-09 dependency import failed: {exc}")
        write_case_metrics(case_dir / "PV-09.independent_fem", result)
        return [result]

    def affine_self_test() -> RunResult:
        self_start = time.perf_counter()
        self_case = "PV-09.affine_self_test"
        self_dir = case_dir / self_case
        try:
            mesh_unit = MeshTet.init_tensor(np.linspace(0.0, 1.0, 5), np.linspace(0.0, 1.0, 5), np.linspace(0.0, 1.0, 5))
            basis_unit = Basis(mesh_unit, ElementTetP1())
            stiffness_unit = asm(laplace, basis_unit)
            rhs_unit = np.zeros(basis_unit.N)
            z_nodes = mesh_unit.p[2]
            d_nodes = np.flatnonzero(np.isclose(z_nodes, 0.0) | np.isclose(z_nodes, 1.0))
            x_bc = np.zeros(basis_unit.N)
            x_bc[np.isclose(z_nodes, 1.0)] = 1.0
            phi_nodes = solve(*condense(stiffness_unit, rhs_unit, x=x_bc, D=d_nodes))
            axis = np.linspace(0.125, 0.875, 5)
            points = np.asarray([[x, y, z] for z in axis for y in axis for x in axis], dtype=float)
            phi_ref, electric_ref, simplices = evaluate_p1_on_tetrahedra(
                points, mesh_unit.p.T, mesh_unit.t.T, phi_nodes
            )
            candidate_rows = [
                {
                    "point_id": f"affine-{idx:04d}",
                    "x": float(point[0]),
                    "y": float(point[1]),
                    "z": float(point[2]),
                    "phi": float(phi_ref[idx]),
                    "Ex": float(electric_ref[idx, 0]),
                    "Ey": float(electric_ref[idx, 1]),
                    "Ez": float(electric_ref[idx, 2]),
                }
                for idx, point in enumerate(points)
            ]
            reference_rows = [
                {
                    "point_id": f"affine-{idx:04d}",
                    "x": float(point[0]),
                    "y": float(point[1]),
                    "z": float(point[2]),
                    "phi": float(point[2]),
                    "Ex": 0.0,
                    "Ey": 0.0,
                    "Ez": -1.0,
                    "reference_tetrahedron_index": int(simplices[idx]),
                }
                for idx, point in enumerate(points)
            ]
            rng = np.random.default_rng(90210)
            permuted_reference = [reference_rows[int(idx)] for idx in rng.permutation(len(reference_rows))]
            metrics, matched = coordinate_matched_errors(candidate_rows, permuted_reference)
            table = self_dir / "affine_self_test_points.csv"
            write_metric_table(table, matched)
            result = evaluate_case(
                ctx,
                self_case,
                self_dir,
                metrics,
                time.perf_counter() - self_start,
                table,
                limit_metrics={"phi_nLinf", "E_rel_L2"},
                artifact_paths={"per_point_comparison": table},
            )
            return result
        except Exception as exc:
            result = failure_result(self_case, self_dir / "metrics.json", time.perf_counter() - self_start, f"{self_case}: independent affine self-test failed: {exc}")
            write_case_metrics(self_dir, result)
            return result

    self_result = affine_self_test()
    if self_result.status == FAIL:
        return [self_result]

    spec_path_source = ROOT / "examples" / "fieldsolver" / "geometry_build" / "quadrupole_rods_occ.json"
    spec = json.loads(spec_path_source.read_text(encoding="utf-8"))
    spec["mesh"]["size_m"] = 0.001
    mesh = case_dir / "mesh" / "quadrupole_rods.msh"
    manifest = case_dir / "mesh" / "quadrupole_rods.geometry.json"
    builder_process, builder_error, generated_spec = run_geometry_builder(ctx, case_dir / "PV-09.independent_fem", spec, "quadrupole_rods.geometry_build.json", mesh, manifest)
    if builder_error:
        result = failure_result("PV-09.independent_fem", manifest, builder_process.seconds if builder_process else 0.0, builder_error)
        result = with_artifacts(result, {"builder": ctx.builder, "geometry_spec": generated_spec, "mesh": mesh, "manifest": manifest})
        write_case_metrics(case_dir / "PV-09.independent_fem", result)
        return [self_result, result]

    output = case_dir / "field" / "quadrupole_icarion.h5"
    axis = np.linspace(-0.0025, 0.0025, 11).astype(float).tolist()
    z_axis = np.linspace(0.005, 0.025, 9).astype(float).tolist()
    config = {
        "fieldsolver": {
            "backend": "fem_tet",
            "geometry": {"source": "file", "path": str(manifest)},
            "boundaries": [
                {"target": "x_rod_positive", "type": "dirichlet", "potential_V": 1.0},
                {"target": "x_rod_negative", "type": "dirichlet", "potential_V": 1.0},
                {"target": "y_rod_positive", "type": "dirichlet", "potential_V": -1.0},
                {"target": "y_rod_negative", "type": "dirichlet", "potential_V": -1.0},
                {"target": "box_walls", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
            ],
            "outputs": [
                {
                    "id": "quadrupole",
                    "kind": "cartesian_field_array",
                    "path": str(output),
                    "grid": {"x_m": axis, "y_m": axis, "z_m": z_axis},
                }
            ],
            "numerics": {"tolerance": 1e-12, "max_iterations": 50000},
        }
    }
    ic_process, ic_error = run_fieldsolver_config(ctx, case_dir / "PV-09.independent_fem", config, "PV-09.independent_fem.json", output)
    if ic_error:
        result = failure_result("PV-09.independent_fem", output, ic_process.seconds if ic_process else 0.0, ic_error)
        result = with_artifacts(result, {"mesh": mesh, "manifest": manifest, "geometry_spec": generated_spec})
        write_case_metrics(case_dir / "PV-09.independent_fem", result)
        return [self_result, result]

    try:
        reference_mesh = load_tet_reference_mesh(mesh)
    except ValueError as exc:
        result = failure_result("PV-09.independent_fem", mesh, time.perf_counter() - start, "PV-09: mesh contains no tetrahedra")
        write_case_metrics(case_dir / "PV-09.independent_fem", result)
        return [self_result, result]

    manifest_data = json.loads(manifest.read_text(encoding="utf-8"))
    electrode_to_group = {str(electrode["id"]): str(electrode["physical_group"]) for electrode in manifest_data.get("electrodes", [])}
    boundary_values = {
        electrode_to_group["x_rod_positive"]: 1.0,
        electrode_to_group["x_rod_negative"]: 1.0,
        electrode_to_group["y_rod_positive"]: -1.0,
        electrode_to_group["y_rod_negative"]: -1.0,
    }
    if not boundary_values:
        result = failure_result("PV-09.independent_fem", mesh, time.perf_counter() - start, "PV-09: independent solver found no Dirichlet boundary nodes")
        write_case_metrics(case_dir / "PV-09.independent_fem", result)
        return [self_result, result]
    reference_solution = solve_pv09_reference(
        mesh, ctx.tet_element_order, boundary_values)
    basis = reference_solution.basis
    sk_seconds = float(reference_solution.metadata["solve_seconds"])
    residual_norm = float(reference_solution.metadata["residual_norm"])
    dirichlet_dof_count = int(reference_solution.metadata["dirichlet_dofs"])

    points = np.asarray([[x, y, z] for z in z_axis for y in axis for x in axis], dtype=float)
    ic_samples = checked_trilinear_sample(output, points)
    ref_phi, ref_e, simplices = evaluate_tet_reference(
        reference_solution, points)
    valid = simplices >= 0
    candidate_rows = []
    reference_rows = []
    for idx, point in enumerate(points):
        if not bool(valid[idx]):
            continue
        point_id = f"quadrupole-{idx:05d}"
        candidate_rows.append(
            {
                "point_id": point_id,
                "x": float(point[0]),
                "y": float(point[1]),
                "z": float(point[2]),
                "phi": float(ic_samples["phi"][idx]),
                "Ex": float(ic_samples["Ex"][idx]),
                "Ey": float(ic_samples["Ey"][idx]),
                "Ez": float(ic_samples["Ez"][idx]),
            }
        )
        reference_rows.append(
            {
                "point_id": point_id,
                "x": float(point[0]),
                "y": float(point[1]),
                "z": float(point[2]),
                "phi": float(ref_phi[idx]),
                "Ex": float(ref_e[idx, 0]),
                "Ey": float(ref_e[idx, 1]),
                "Ez": float(ref_e[idx, 2]),
                "reference_tetrahedron_index": int(simplices[idx]),
            }
        )
    rng = np.random.default_rng(91009)
    metrics, matched = coordinate_matched_errors(candidate_rows, [reference_rows[int(idx)] for idx in rng.permutation(len(reference_rows))])

    matched_by_coord = {coordinate_key([row["x"], row["y"], row["z"]]): row for row in matched}
    phi_scale = max(max(abs(float(row["phi_reference"])) for row in matched), 1e-30)
    even_x: list[float] = []
    even_y: list[float] = []
    for row in matched:
        x = float(row["x"])
        y = float(row["y"])
        z = float(row["z"])
        mirror_x = matched_by_coord.get(coordinate_key([-x, y, z]))
        mirror_y = matched_by_coord.get(coordinate_key([x, -y, z]))
        if mirror_x is not None:
            even_x.append(abs(float(row["phi_reference"]) - float(mirror_x["phi_reference"])) / phi_scale)
        if mirror_y is not None:
            even_y.append(abs(float(row["phi_reference"]) - float(mirror_y["phi_reference"])) / phi_scale)
    metrics = {
        **metrics,
        "reference_valid_sample_fraction": float(np.mean(valid)),
        "skfem_solve_seconds": sk_seconds,
        "matrix_dimension": float(basis.N),
        "dirichlet_dof_count": float(dirichlet_dof_count),
        "linear_solver_direct": 1.0,
        "solve_tolerance": 1e-12,
        "residual_norm": residual_norm,
        "quadrupole_phi_even_x_residual": float(max(even_x) if even_x else 0.0),
        "quadrupole_phi_even_y_residual": float(max(even_y) if even_y else 0.0),
        **mesh_stats(mesh),
    }
    metrics["independent_reference_self_test_pass"] = 1.0
    comparison_metrics, symmetry_metrics = split_pv09_metrics(metrics)
    point_cloud = write_point_cloud(case_dir / "PV-09" / "quadrupole_reference_points.json", points)
    per_point = case_dir / "PV-09.independent_fem" / "quadrupole_per_point_comparison.csv"
    write_metric_table(per_point, matched)
    reference_metadata = case_dir / "PV-09.independent_fem" / "independent_reference_metadata.json"
    write_json(
        reference_metadata,
        {
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "meshio_version": meshio.__version__,
            "scikit_fem_version": importlib.metadata.version("scikit-fem"),
            "element_order": ctx.tet_element_order,
            "matrix_dimension": int(basis.N),
            "dirichlet_dof_count": dirichlet_dof_count,
            "linear_solver": "scikit-fem direct solve",
            "solve_tolerance": 1e-12,
            "residual_norm": residual_norm,
            "mesh_sha256": sha256_file(mesh),
            "point_cloud_sha256": sha256_file(point_cloud),
            "per_point_comparison_sha256": sha256_file(per_point),
            "comparison_matching": "coordinate",
            "field_evaluation": (
                f"P{ctx.tet_element_order} barycentric evaluation on original "
                "Gmsh tetrahedral connectivity"
            ),
            "tetrahedron_index_semantics": "zero-based index into the original mesh tetrahedra array",
            "reference_order_permuted": True,
            "deterministic_interior_point_count": int(points.shape[0]),
        },
    )
    result = evaluate_case(
        ctx,
        "PV-09.independent_fem",
        case_dir / "PV-09.independent_fem",
        comparison_metrics,
        (ic_process.seconds if ic_process else 0.0) + sk_seconds,
        output,
        limit_metrics={
            "phi_nLinf",
            "phi_rel_L2",
            "E_rel_L2",
            "Ex_rel_L2",
            "Ey_rel_L2",
            "Ez_rel_L2",
            "field_vector_correlation",
            "common_valid_point_count",
            "reference_valid_sample_fraction",
            "nonzero_transverse_field_max",
            "residual_norm",
            "independent_reference_self_test_pass",
        },
        artifact_paths={
            "mesh": mesh,
            "manifest": manifest,
            "geometry_spec": generated_spec,
            "field": output,
            "point_cloud": point_cloud,
            "per_point_comparison": per_point,
            "reference_metadata": reference_metadata,
        },
    )
    symmetry_result = diagnostic_result(
        "PV-09.quadrupole_mesh_symmetry",
        per_point,
        0.0,
        symmetry_metrics,
        "diagnostic only: quadrupole symmetry reflects the current unstructured mesh discretization",
    )
    symmetry_result = with_artifacts(
        symmetry_result,
        {"mesh": mesh, "per_point_comparison": per_point, "reference_metadata": reference_metadata},
    )
    write_case_metrics(case_dir / "PV-09.quadrupole_mesh_symmetry", symmetry_result)
    return [self_result, result, symmetry_result]


def pv10_fieldsolver_config(output: Path) -> dict[str, object]:
    config = parameterized_rotational_plate_config("rotational_symmetric_fem", output, 20.0, 0.0, 0.02, 35, 81)
    config["fieldsolver"]["outputs"][0]["grid"] = {
        "x_m": np.linspace(-0.004, 0.004, 5).astype(float).tolist(),
        "y_m": np.linspace(-0.004, 0.004, 5).astype(float).tolist(),
        "z_m": np.linspace(0.001, 0.019, 19).astype(float).tolist(),
    }
    return config


def pv10_p2_fieldsolver_config(manifest: Path, output: Path) -> dict[str, object]:
    config = generated_tet_plate_config(manifest, output, 20.0, 0.0, 9)
    config["fieldsolver"]["numerics"] = {
        "tolerance": 1e-12,
        "max_iterations": 50000,
        "preconditioner": "jacobi",
    }
    config["fieldsolver"]["outputs"][0]["grid"] = {
        "x_m": np.linspace(-0.004, 0.004, 5).astype(float).tolist(),
        "y_m": np.linspace(-0.004, 0.004, 5).astype(float).tolist(),
        "z_m": np.linspace(0.001, 0.019, 19).astype(float).tolist(),
    }
    return config


def write_pv10_ion_cloud(path: Path) -> None:
    write_json(
        path,
        {
            "ions": [
                {
                    "species": PV10_SPECIES,
                    "pos": PV10_INITIAL_POSITION[0].astype(float).tolist(),
                    "vel": PV10_INITIAL_VELOCITY[0].astype(float).tolist(),
                    "birth_time": 0.0,
                }
            ]
        },
    )


def pv10_species_properties() -> tuple[float, float]:
    raw = json.loads((ROOT / "data" / "species_database_v1.json").read_text(encoding="utf-8"))
    species = raw["species"][PV10_SPECIES]
    mass_kg = float(species["mass_amu"]) * AMU_TO_KG
    charge_c = float(species["charge"]) * ELEM_CHARGE_C
    return mass_kg, charge_c


def pv10_runtime_config(
    output_dir: Path,
    trajectory_name: str,
    ion_cloud: Path,
    field_path: Path | None,
    axial_v: float,
    *,
    field_scale: float = 1.0,
    total_time_s: float = 5e-9,
    dt_s: float = 1e-9,
    write_interval: int = 1,
) -> dict[str, object]:
    fields: dict[str, object]
    if field_path is None:
        fields = {"DC": {"axial_V": axial_v}}
    else:
        fields = {
            "field_array_terms": [
                {
                    "file": str(field_path),
                    "scale_type": "Constant",
                    "constant_V": field_scale,
                    "outside_grid_policy": "error",
                }
            ]
        }
    return {
        "simulation": {
            "total_time_s": total_time_s,
            "dt_s": dt_s,
            "write_interval": write_interval,
            "integrator": "RK4",
            "enable_gpu": False,
            "enable_openmp": False,
            "rng_seed": 42,
        },
        "physics": {
            "collision_model": "NoCollisions",
            "enable_reactions": False,
            "enable_space_charge": False,
        },
        "output": {
            "folder": str(output_dir),
            "trajectory_file": trajectory_name,
            "print_progress": False,
        },
        "ions": {"from_file": str(ion_cloud)},
        "species_database": str(ROOT / "data" / "species_database_v1.json"),
        "domains": [
            {
                "name": "drift_region",
                "instrument": "IMS",
                "geometry": {"origin_m": [0.0, 0.0, 0.0], "length_m": 0.02, "radius_m": 0.005},
                "env": {
                    "temperature_K": 300.0,
                    "pressure_Pa": 1.0,
                    "gas_species": "N2",
                    "gas_velocity_m_s": [0.0, 0.0, 0.0],
                },
                "fields": fields,
            }
        ],
    }


def corrupt_pv10_field(path: Path, mode: str) -> None:
    with h5py.File(path, "r+") as handle:
        if mode == "zero_fieldarray":
            for name in ("Ex", "Ey", "Ez", "phi"):
                handle[name][...] = 0.0
        elif mode == "reversed_ez":
            handle["Ez"][...] = -np.asarray(handle["Ez"])
        else:
            raise ValueError(f"unknown PV-10 negative control {mode}")


def perturb_trajectory(path: Path) -> None:
    with h5py.File(path, "r+") as handle:
        data = handle["/trajectory/positions"]
        data[-1, 0, 2] = float(data[-1, 0, 2]) + 1e-6


def run_pv10_scale(
    ctx: PhysicalContext,
    case_dir: Path,
    field_output: Path,
    field_metrics: dict[str, float],
    *,
    case_id: str,
    scale: float,
    negative_control: str,
    dt_s: float,
    write_interval: int,
    coarse_metrics: dict[str, float] | None = None,
) -> RunResult:
    start = time.perf_counter()
    ion_cloud = case_dir / "runtime" / "ion_cloud.json"
    write_pv10_ion_cloud(ion_cloud)
    total_time_s = 5e-9
    axial_v = 20.0 * scale
    analytic_dir = case_dir / "runtime" / f"{case_id}_analytic_output"
    fieldarray_dir = case_dir / "runtime" / f"{case_id}_fieldarray_output"
    analytic_traj = analytic_dir / "trajectory.h5"
    fieldarray_traj = fieldarray_dir / "trajectory.h5"
    analytic_config = pv10_runtime_config(
        analytic_dir,
        "trajectory.h5",
        ion_cloud,
        None,
        axial_v,
        total_time_s=total_time_s,
        dt_s=dt_s,
        write_interval=write_interval,
    )
    field_scale = scale * 0.9 if negative_control == "wrong_runtime_scale" else scale
    fieldarray_config = pv10_runtime_config(
        fieldarray_dir,
        "trajectory.h5",
        ion_cloud,
        field_output,
        0.0,
        field_scale=field_scale,
        total_time_s=total_time_s,
        dt_s=dt_s,
        write_interval=write_interval,
    )

    analytic_process, analytic_error = run_runtime_config(ctx, case_dir / f"{case_id}.analytic_runtime", analytic_config, "analytic.json", analytic_traj)
    runtime_artifacts = {
        "icarion_main": ctx.icarion_main,
        "field_array": field_output,
        "ion_cloud": ion_cloud,
        "analytic_runtime_config": case_dir / f"{case_id}.analytic_runtime" / "runtime" / "analytic.json",
        "fieldarray_runtime_config": case_dir / f"{case_id}.fieldarray_runtime" / "runtime" / "fieldarray.json",
        "analytic_trajectory": analytic_traj,
        "fieldarray_trajectory": fieldarray_traj,
        "analytic_stdout": analytic_process.stdout if analytic_process else None,
        "analytic_stderr": analytic_process.stderr if analytic_process else None,
    }
    if analytic_error:
        result = failure_result(case_id, analytic_traj, analytic_process.seconds if analytic_process else 0.0, analytic_error)
        result = with_artifacts(result, runtime_artifacts)
        write_case_metrics(case_dir / case_id, result)
        return result
    fieldarray_process, fieldarray_error = run_runtime_config(ctx, case_dir / f"{case_id}.fieldarray_runtime", fieldarray_config, "fieldarray.json", fieldarray_traj)
    runtime_artifacts.update(
        {
            "fieldarray_stdout": fieldarray_process.stdout if fieldarray_process else None,
            "fieldarray_stderr": fieldarray_process.stderr if fieldarray_process else None,
        }
    )
    if fieldarray_error:
        result = failure_result(case_id, fieldarray_traj, fieldarray_process.seconds if fieldarray_process else 0.0, fieldarray_error)
        result = with_artifacts(result, runtime_artifacts)
        write_case_metrics(case_dir / case_id, result)
        return result
    if negative_control == "perturbed_trajectory":
        perturb_trajectory(fieldarray_traj)

    try:
        analytic_data = load_trajectory_hdf5(analytic_traj)
        fieldarray_data = load_trajectory_hdf5(fieldarray_traj)
        metrics = compare_trajectories(analytic_data, fieldarray_data)
        mass_kg, charge_c = pv10_species_properties()
        electric = np.array([0.0, 0.0, 1000.0 * scale], dtype=float)
        metrics.update(
            compare_trajectory_to_closed_form(
                analytic_data,
                PV10_INITIAL_POSITION,
                PV10_INITIAL_VELOCITY,
                electric,
                charge_c,
                mass_kg,
                "analytic_runtime_vs_closed_form",
            )
        )
        metrics.update(
            compare_trajectory_to_closed_form(
                fieldarray_data,
                PV10_INITIAL_POSITION,
                PV10_INITIAL_VELOCITY,
                electric,
                charge_c,
                mass_kg,
                "fieldarray_runtime_vs_closed_form",
            )
        )
        if coarse_metrics is not None:
            position_error = max(
                metrics["analytic_runtime_vs_closed_form_max_position"],
                metrics["fieldarray_runtime_vs_closed_form_max_position"],
            )
            velocity_error = max(
                metrics["analytic_runtime_vs_closed_form_max_velocity"],
                metrics["fieldarray_runtime_vs_closed_form_max_velocity"],
            )
            coarse_position_error = max(
                coarse_metrics["analytic_runtime_vs_closed_form_max_position"],
                coarse_metrics["fieldarray_runtime_vs_closed_form_max_position"],
            )
            coarse_velocity_error = max(
                coarse_metrics["analytic_runtime_vs_closed_form_max_velocity"],
                coarse_metrics["fieldarray_runtime_vs_closed_form_max_velocity"],
            )
            metrics["dt_half_position_error_growth"] = max(0.0, position_error - coarse_position_error)
            metrics["dt_half_velocity_error_growth"] = max(0.0, velocity_error - coarse_velocity_error)
    except Exception as exc:
        result = failure_result(case_id, fieldarray_traj, time.perf_counter() - start, f"{case_id}: trajectory comparison failed: {exc}")
        result = with_artifacts(result, runtime_artifacts)
        write_case_metrics(case_dir / case_id, result)
        return result
    metrics.update({f"field_precheck_{key}": value for key, value in field_metrics.items()})
    metrics["field_scale"] = float(scale)
    metrics["runtime_field_scale"] = float(field_scale)
    metrics["dt_s"] = float(dt_s)
    limit_metrics = {
        "max_position_difference_m",
        "max_velocity_difference_m_s",
        "rms_position_difference_m",
        "rms_velocity_difference_m_s",
        "field_precheck_phi_nLinf",
        "field_precheck_E_rel_L2",
        "field_precheck_E_transverse_max_abs",
        "analytic_runtime_vs_closed_form_max_position",
        "analytic_runtime_vs_closed_form_max_velocity",
        "fieldarray_runtime_vs_closed_form_max_position",
        "fieldarray_runtime_vs_closed_form_max_velocity",
    }
    if coarse_metrics is not None:
        limit_metrics.update({"dt_half_position_error_growth", "dt_half_velocity_error_growth"})
    result = evaluate_case(ctx, case_id, case_dir / case_id, metrics, time.perf_counter() - start, fieldarray_traj, limit_metrics=limit_metrics, artifact_paths=runtime_artifacts)
    return result


def run_pv10(ctx: PhysicalContext, case_dir: Path) -> list[RunResult]:
    missing = required_executable_results(ctx, case_dir, ["PV-10.unit.dt", "PV-10.unit.dt_half", "PV-10.scale_0p4.dt", "PV-10.scale_0p4.dt_half"], fieldsolver=True, icarion_main=True)
    if missing:
        return missing
    start = time.perf_counter()
    field_output = case_dir / "field" / "parallel_plate_20V.h5"
    field_artifacts: dict[str, Path | None] = {}
    diagnostics: list[RunResult] = []
    if ctx.tet_element_order == 2:
        builder_missing = required_executable_results(
            ctx, case_dir, ["PV-10"], builder=True)
        if builder_missing:
            return builder_missing
        mesh = case_dir / "mesh" / "trajectory_plate.msh"
        manifest = case_dir / "mesh" / "trajectory_plate.geometry.json"
        builder_process, builder_error, spec_path = run_geometry_builder(
            ctx,
            case_dir / "PV-10.fieldsolver",
            trajectory_plate_geometry_spec(),
            "trajectory_plate.geometry_build.json",
            mesh,
            manifest,
        )
        if builder_error:
            result = failure_result(
                "PV-10",
                manifest,
                builder_process.seconds if builder_process else 0.0,
                builder_error,
            )
            result = with_artifacts(
                result,
                {"builder": ctx.builder, "geometry_spec": spec_path, "mesh": mesh,
                 "manifest": manifest},
            )
            write_case_metrics(case_dir / "PV-10", result)
            return [result]
        fs_config = pv10_p2_fieldsolver_config(manifest, field_output)
        field_artifacts = {
            "builder": ctx.builder,
            "geometry_spec": spec_path,
            "mesh": mesh,
            "manifest": manifest,
        }
        default_output = case_dir / "field" / "parallel_plate_20V_default_tolerance.h5"
        default_config = json.loads(json.dumps(fs_config))
        default_config["fieldsolver"].pop("numerics", None)
        default_config["fieldsolver"]["outputs"][0]["path"] = str(default_output)
        default_process, default_error = run_fieldsolver_config(
            ctx,
            case_dir / "PV-10.default_tolerance_diagnostic",
            default_config,
            "fieldsolver_default_tolerance.json",
            default_output,
        )
        if default_error:
            default_result = diagnostic_result(
                "PV-10.default_tolerance_diagnostic",
                default_output,
                default_process.seconds if default_process else 0.0,
                {},
                default_error,
            )
        else:
            default_metrics = plate_metrics_from_field(
                default_output, 20.0, 0.0, 0.02)
            with h5py.File(default_output, "r") as handle:
                default_metrics.update({
                    "solver_tolerance": float(handle.attrs["solver_tolerance"]),
                    "solver_iterations": float(handle.attrs["solver_iterations"]),
                    "solver_relative_residual": float(
                        handle.attrs["solver_relative_residual"]),
                })
            default_result = diagnostic_result(
                "PV-10.default_tolerance_diagnostic",
                default_output,
                default_process.seconds,
                default_metrics,
                "diagnostic only: general default solver tolerance",
            )
        default_result = with_artifacts(
            default_result,
            {
                **field_artifacts,
                "field_array": default_output,
                "fieldsolver_config": (
                    case_dir / "PV-10.default_tolerance_diagnostic"
                    / "config" / "fieldsolver_default_tolerance.json"
                ),
                "fieldsolver_stdout": (
                    default_process.stdout if default_process else None),
                "fieldsolver_stderr": (
                    default_process.stderr if default_process else None),
            },
        )
        write_case_metrics(
            case_dir / "PV-10.default_tolerance_diagnostic", default_result)
        diagnostics.append(default_result)
    else:
        fs_config = pv10_fieldsolver_config(field_output)
    process, error = run_fieldsolver_config(ctx, case_dir / "PV-10.fieldsolver", fs_config, "fieldsolver.json", field_output)
    if error:
        result = failure_result("PV-10", field_output, process.seconds if process else 0.0, error)
        result = with_artifacts(result, field_artifacts)
        write_case_metrics(case_dir / "PV-10", result)
        return [result]
    negative_control = ctx.pv10_negative_control
    if negative_control in ("zero_fieldarray", "reversed_ez"):
        corrupt_pv10_field(field_output, negative_control)
    try:
        field_metrics = plate_metrics_from_field(field_output, 20.0, 0.0, 0.02)
    except Exception as exc:
        result = failure_result("PV-10", field_output, process.seconds, f"PV-10: generated FieldArray failed precheck: {exc}")
        write_case_metrics(case_dir / "PV-10", result)
        return [result]
    unit_dt = run_pv10_scale(ctx, case_dir, field_output, field_metrics, case_id="PV-10.unit.dt", scale=1.0, negative_control=negative_control, dt_s=1e-9, write_interval=1)
    results = [unit_dt]
    if unit_dt.status != FAIL or ctx.tet_element_order == 2:
        results.append(
            run_pv10_scale(
                ctx,
                case_dir,
                field_output,
                field_metrics,
                case_id="PV-10.unit.dt_half",
                scale=1.0,
                negative_control=negative_control,
                dt_s=0.5e-9,
                write_interval=2,
                coarse_metrics=unit_dt.metrics,
            )
        )
    if negative_control == "none":
        scale_dt = run_pv10_scale(ctx, case_dir, field_output, field_metrics, case_id="PV-10.scale_0p4.dt", scale=0.4, negative_control=negative_control, dt_s=1e-9, write_interval=1)
        results.append(scale_dt)
        if scale_dt.status != FAIL or ctx.tet_element_order == 2:
            results.append(
                run_pv10_scale(
                    ctx,
                    case_dir,
                    field_output,
                    field_metrics,
                    case_id="PV-10.scale_0p4.dt_half",
                    scale=0.4,
                    negative_control=negative_control,
                    dt_s=0.5e-9,
                    write_interval=2,
                    coarse_metrics=scale_dt.metrics,
                )
            )
    return [*diagnostics, *results]


def build_registry() -> dict[str, PhysicalCase]:
    cases = [
        PhysicalCase("PV-01", "Parallel-plate analytical field", run_pv01),
        PhysicalCase("PV-02", "Coaxial analytical field", run_pv02),
        PhysicalCase("PV-03", "Rotational FD versus rotational FEM", run_pv03),
        PhysicalCase("PV-04", "Rotational FEM versus full 3D FEM", run_pv04),
        PhysicalCase("PV-05", "Non-zero Neumann boundary condition", run_pv05),
        PhysicalCase("PV-06", "Floating electrode with non-zero charge", run_pv06),
        PhysicalCase("PV-07", "Multi-electrode superposition", run_pv07),
        PhysicalCase("PV-08", "Grid and mesh refinement study", run_pv08),
        PhysicalCase("PV-09", "Independent solver comparison", run_pv09),
        PhysicalCase("PV-10", "FieldSolver to runtime trajectory parity", run_pv10),
    ]
    return {case.case_id: case for case in cases}


def write_summary_csv(path: Path, results: list[RunResult]) -> None:
    metric_keys = sorted({key for result in results for key in result.metrics})
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["case", "status", "reason", "limits", "seconds", "output", *metric_keys])
        writer.writeheader()
        for result in results:
            row = {
                "case": result.case,
                "status": result.status,
                "reason": result.reason,
                "limits": json.dumps(result.limits or {}, sort_keys=True, separators=(",", ":")),
                "seconds": f"{result.seconds:.6g}",
                "output": str(result.output),
            }
            row.update({key: f"{value:.6g}" for key, value in result.metrics.items()})
            writer.writerow(row)


def write_report(path: Path, results: list[RunResult]) -> None:
    thresholds = load_thresholds()
    lines = ["# FieldSolver Physical Validation Report", "", "## Results", ""]
    for result in results:
        lines.append(f"- **{result.case}** {result.status}: {result.reason or 'ok'}")
    lines.extend(["", "## Metrics And Limits", "", "| Case | Metric | Observed | Limit | Comparator | Units | Normalization | Rationale | Status |", "| --- | --- | ---: | ---: | --- | --- | --- | --- | --- |"])
    for result in results:
        try:
            threshold_key = threshold_key_for_case(thresholds, result.case)
        except KeyError:
            threshold_key = result.case.split(".", 1)[0]
        metric_names = sorted(set(result.metrics) | set(result.limits or {}))
        for metric in metric_names:
            observed = result.metrics.get(metric)
            limit = (result.limits or {}).get(metric)
            spec = thresholds.get(threshold_key, {}).get(metric)
            observed_text = "" if observed is None else f"{observed:.6g}"
            limit_text = "" if limit is None else f"{limit:.6g}"
            comparator = "" if spec is None else spec.comparator
            units = "" if spec is None else spec.units
            normalization = "" if spec is None else spec.normalization
            rationale = "" if spec is None else spec.rationale.replace("|", "\\|")
            lines.append(f"| {result.case} | {metric} | {observed_text} | {limit_text} | {comparator} | {units} | {normalization} | {rationale} | {result.status} |")
    lines.extend(["", "## Artifact Hashes", "", "| Case | Artifact | SHA256 |", "| --- | --- | --- |"])
    for result in results:
        for name, digest in sorted((result.artifacts or {}).items()):
            lines.append(f"| {result.case} | {name} | {digest or ''} |")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_release_aggregation(path_json: Path, path_md: Path, results: list[RunResult], manifest: dict[str, object], preset: str, selected: list[str]) -> None:
    expected = expected_subcases_for(preset, selected)
    produced = {result.case for result in results}
    missing = [case_id for case_id in expected if case_id not in produced]
    not_implemented = [
        result.case
        for result in results
        if "NOT_IMPLEMENTED" in (result.reason or "").upper() or "NOT IMPLEMENTED" in (result.reason or "").upper()
    ]
    non_finite: list[dict[str, object]] = []
    for result in results:
        for metric, value in result.metrics.items():
            if not np.isfinite(float(value)):
                non_finite.append({"case": result.case, "metric": metric, "value": value})
    failing = [result.case for result in results if result.status == FAIL]
    verdict = "PHYSICAL_VALIDATION_RELEASE_PASS" if not missing and not not_implemented and not non_finite and not failing else "PHYSICAL_VALIDATION_RELEASE_FAIL"
    evidence = {
        "schema_version": "1.0.0",
        "verdict": verdict,
        "preset": preset,
        "selected_cases": selected,
        "expected_subcases": expected,
        "missing_subcases": missing,
        "not_implemented_cases": not_implemented,
        "non_finite_metrics": non_finite,
        "failing_cases": failing,
        "manifest": manifest,
        "cases": [
            {
                "case": result.case,
                "status": result.status,
                "reason": result.reason,
                "metrics": result.metrics,
                "limits": result.limits or {},
                "artifacts": result.artifacts or {},
            }
            for result in results
        ],
    }
    write_json(path_json, evidence)
    lines = [
        "# FieldSolver Physical Release Evidence",
        "",
        f"Verdict: {verdict}",
        "",
        "## Coverage",
        "",
        f"- Expected mandatory subcases: {len(expected)}",
        f"- Produced mandatory subcases: {len([case_id for case_id in expected if case_id in produced])}",
        f"- Missing mandatory subcases: {len(missing)}",
        f"- Non-finite metrics: {len(non_finite)}",
        f"- NOT_IMPLEMENTED results: {len(not_implemented)}",
        "",
        "## Results",
        "",
    ]
    for result in results:
        lines.append(f"- {result.case}: {result.status} ({result.reason or 'ok'})")
    if missing:
        lines.extend(["", "## Missing", ""])
        lines.extend(f"- {case_id}" for case_id in missing)
    path_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def expected_subcases_for(preset: str, selected: list[str]) -> tuple[str, ...]:
    matrix = SMOKE_EXPECTED_SUBCASES if preset == "smoke" else RELEASE_EXPECTED_SUBCASES
    return tuple(case for case in matrix if case.split(".", 1)[0] in selected)


def mandatory_subcase_failures(ctx: PhysicalContext, selected: list[str], results: list[RunResult]) -> list[RunResult]:
    produced = {result.case for result in results}
    missing = [case for case in expected_subcases_for(ctx.preset, selected) if case not in produced]
    failures: list[RunResult] = []
    for case_id in missing:
        case_dir = ctx.output_dir / case_id.split(".", 1)[0] / case_id
        result = failure_result(case_id, case_dir / "metrics.json", 0.0, f"{case_id}: mandatory subcase was not produced")
        write_case_metrics(case_dir, result)
        failures.append(result)
    return failures


def resolve_optional_path(value: str | None) -> Path | None:
    if not value:
        return None
    path = Path(value)
    return path if path.is_absolute() else (Path.cwd() / path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preset", choices=("smoke", "release"), default="smoke")
    parser.add_argument("--case", dest="case_id", default=None, help="Run one case ID, e.g. PV-01")
    parser.add_argument(
        "--cases",
        default=None,
        help="Run a comma-separated set of case IDs in one aggregated campaign.",
    )
    parser.add_argument("--output-dir", type=Path, default=ROOT / "validation" / "runs" / "fieldsolver_physical_validation")
    parser.add_argument("--fieldsolver", default=None)
    parser.add_argument("--icarion-main", default=None)
    parser.add_argument("--builder", default=None)
    parser.add_argument("--reference-solver", choices=("auto", "scikit-fem", "off"), default="auto")
    parser.add_argument("--thresholds", type=Path, default=DEFAULT_THRESHOLDS)
    parser.add_argument("--builder-timeout-s", type=float, default=60.0)
    parser.add_argument("--fieldsolver-timeout-s", type=float, default=120.0)
    parser.add_argument("--runtime-timeout-s", type=float, default=60.0)
    parser.add_argument("--pv08-mode", choices=("all", "rotational-only"), default="all")
    parser.add_argument(
        "--tet-element-order",
        type=int,
        choices=(1, 2),
        default=1,
        help="Use this potential basis order for fem_tet subcases; default preserves P1.",
    )
    parser.add_argument(
        "--pv10-negative-control",
        choices=("none", "zero_fieldarray", "reversed_ez", "perturbed_trajectory", "wrong_runtime_scale"),
        default="none",
    )
    parser.add_argument(
        "--pv07-negative-control",
        choices=("none", "wrong_runtime_scale"),
        default="none",
    )
    args = parser.parse_args()

    thresholds = load_thresholds(args.thresholds)
    output_dir = args.output_dir if args.output_dir.is_absolute() else ROOT / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    registry = build_registry()
    if args.case_id and args.cases:
        raise SystemExit("--case and --cases are mutually exclusive")
    if args.cases:
        selected = [value.strip() for value in args.cases.split(",") if value.strip()]
        if not selected:
            raise SystemExit("--cases requires at least one case ID")
    else:
        selected = [args.case_id] if args.case_id else list(
            SMOKE_CASES if args.preset == "smoke" else RELEASE_CASES)
    missing = [case_id for case_id in selected if case_id not in registry]
    if missing:
        raise SystemExit(f"Unknown physical validation case(s): {', '.join(missing)}")

    ctx = PhysicalContext(
        output_dir=output_dir,
        thresholds=thresholds,
        fieldsolver=resolve_optional_path(args.fieldsolver),
        icarion_main=resolve_optional_path(args.icarion_main),
        builder=resolve_optional_path(args.builder),
        reference_solver=args.reference_solver,
        preset=args.preset,
        builder_timeout_s=args.builder_timeout_s,
        fieldsolver_timeout_s=args.fieldsolver_timeout_s,
        runtime_timeout_s=args.runtime_timeout_s,
        pv10_negative_control=args.pv10_negative_control,
        pv07_negative_control=args.pv07_negative_control,
        pv08_mode=args.pv08_mode,
        tet_element_order=args.tet_element_order,
    )

    results: list[RunResult] = []
    for case_id in selected:
        case = registry[case_id]
        case_dir = output_dir / case_id
        for subdir in ("config", "mesh", "field", "runtime"):
            (case_dir / subdir).mkdir(parents=True, exist_ok=True)
        try:
            case_results = case.run(ctx, case_dir)
        except Exception as exc:
            case_results = [failure_result(case_id, case_dir / "metrics.json", 0.0, f"{case_id}: unhandled validation error: {exc}")]
            write_case_metrics(case_dir, case_results[0])
        results.extend(case_results)
        for result in case_results:
            print(f"{result.status} {result.case} {case.title}: {result.reason or 'ok'}")

    missing_mandatory = mandatory_subcase_failures(ctx, selected, results)
    for result in missing_mandatory:
        print(f"{result.status} {result.case} mandatory subcase: {result.reason}")
    results.extend(missing_mandatory)

    runner_path = Path(__file__).resolve()
    runner_sha256 = sha256_file(runner_path)
    shared_validation_path = runner_path.parent / "physical_validation.py"
    tests_path = runner_path.parent / "tests" / "test_physical_validation.py"
    connectivity_fixture_path = runner_path.parent / "tests" / "fixtures" / "connectivity_sensitive_tet_mesh.json"
    manifest = {
        "schema_version": "1.0.0",
        "preset": args.preset,
        "tet_element_order": args.tet_element_order,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "git_hash": subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True, stdout=subprocess.PIPE, check=False).stdout.strip(),
        "python": sys.version,
        "platform": platform.platform(),
        "thread_environment": {
            key: os.environ.get(key)
            for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
        },
        "executables": {
            "fieldsolver": str(ctx.fieldsolver) if ctx.fieldsolver else None,
            "fieldsolver_sha256": sha256_file(ctx.fieldsolver),
            "icarion_main": str(ctx.icarion_main) if ctx.icarion_main else None,
            "icarion_main_sha256": sha256_file(ctx.icarion_main),
            "builder": str(ctx.builder) if ctx.builder else None,
            "builder_sha256": sha256_file(ctx.builder),
        },
        "threshold_file": str(args.thresholds),
        "threshold_file_sha256": sha256_file(args.thresholds),
        "validation_scripts": {
            "runner": str(runner_path),
            "runner_sha256": runner_sha256,
            "pv08_module": str(runner_path),
            "pv08_module_sha256": runner_sha256,
            "pv09_independent_reference_module": str(runner_path),
            "pv09_independent_reference_module_sha256": runner_sha256,
            "shared_validation_module": str(shared_validation_path),
            "shared_validation_module_sha256": sha256_file(shared_validation_path),
            "tests": str(tests_path),
            "tests_sha256": sha256_file(tests_path),
            "connectivity_fixture": str(connectivity_fixture_path),
            "connectivity_fixture_sha256": sha256_file(connectivity_fixture_path),
        },
    }
    write_json(output_dir / "physical_validation_manifest.json", manifest)
    write_summary_csv(output_dir / "summary.csv", results)
    write_json(
        output_dir / "summary.json",
        [
            {
                "case": result.case,
                "status": result.status,
                "reason": result.reason,
                "seconds": result.seconds,
                "metrics": result.metrics,
                "limits": result.limits or {},
                "artifacts": result.artifacts or {},
            }
            for result in results
        ],
    )
    write_report(output_dir / "report.md", results)
    write_release_aggregation(output_dir / "release_evidence.json", output_dir / "release_report.md", results, manifest, args.preset, selected)
    exit_code, message = final_status(results)
    print(message)
    print(f"Summary: {output_dir / 'summary.csv'}")
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
