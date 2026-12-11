#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Validate production straight-sided P2 Tet-FEM against scikit-fem."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import h5py
import meshio
import numpy as np
import scipy
import skfem
from p2_fem_reference import (
    evaluate_solution,
    load_gmsh_tet_mesh,
    solve_dirichlet_laplace,
)
from physical_validation import (
    charge_metrics,
    checked_trilinear_sample,
    coaxial_solution,
    quadrupole_coefficients,
    quadrupole_symmetry_metrics,
    scalar_error_metrics,
    vector_error_metrics,
)
from run_fieldsolver_physical_validation import azimuthal_symmetry_metrics, run_command
from run_p2_fem_study import (
    annular_points,
    quadrupole_points,
    sha256_file,
)

ROOT = Path(__file__).resolve().parents[3]
DECISIONS = (
    "P2_CPP_CORE_PROMOTION_CANDIDATE",
    "P2_CPP_CORE_PROMISING_BUT_NOT_READY",
    "P2_CPP_CORE_REJECTED",
)
PARITY_LIMITS = {"phi_relative_error": 1e-9, "E_relative_error": 1e-8}
PHYSICAL_THRESHOLDS = ROOT / "validation/fieldsolver/physical_validation_thresholds.json"
P1_ACCEPTED_SUMMARY = ROOT / "validation/runs/p2_fem_feasibility/p2_fem_summary.json"
PROMOTION_REQUIREMENTS = (
    ("affine.parity", ("phi_relative_error", "E_relative_error")),
    ("affine.conservative", (
        "path_work_endpoint_error_V", "closed_loop_circulation_V")),
    ("p1.compatibility", (
        "omitted_vs_explicit_max_abs", "accepted_baseline_max_abs")),
    ("annular.1p50mm.parity", tuple(PARITY_LIMITS)),
    ("annular.1p50mm.conservative", (
        "path_work_endpoint_error_V", "closed_loop_circulation_V")),
    ("annular.1p50mm.resources", (
        "fem_vertex_dofs", "fem_edge_dofs", "fem_total_dofs",
        "fem_matrix_nonzeros", "solver_iterations",
        "solver_relative_residual", "solver_absolute_residual",
        "assembly_seconds", "solve_seconds", "field_sampling_seconds",
        "peak_rss_mib", "estimated_matrix_storage_bytes")),
    ("annular.1p00mm.parity", tuple(PARITY_LIMITS)),
    ("annular.1p00mm.conservative", (
        "path_work_endpoint_error_V", "closed_loop_circulation_V")),
    ("annular.1p00mm.physical", (
        "phi_nLinf", "E_rel_L2", "Er_azimuthal_rel_range",
        "Etheta_rel_max", "Ez_azimuthal_abs_range",
        "charge_rel_error_radius_1", "charge_rel_error_radius_2",
        "charge_radius_consistency", "rz_phi_nLinf", "rz_E_rel_L2",
    )),
    ("quadrupole.symmetric.parity", tuple(PARITY_LIMITS)),
    ("quadrupole.symmetric.conservative", (
        "path_work_endpoint_error_V", "closed_loop_circulation_V")),
    ("quadrupole.perturbed.parity", tuple(PARITY_LIMITS)),
    ("quadrupole.perturbed.conservative", (
        "path_work_endpoint_error_V", "closed_loop_circulation_V")),
    ("quadrupole.perturbed.physical", (
        "asymmetry_retention_ratio_min", "asymmetry_retention_ratio_max")),
    ("quadrupole.symmetric.physical", (
        "quadrupole_phi_symmetry_linf",
        "quadrupole_field_symmetry_linf",
        "central_unwanted_dipole",
        "quadrupole_gradient_coefficient_V_per_m2",
        "phi_symmetry_vs_p1_ratio",
        "field_symmetry_vs_p1_ratio",
        "central_dipole_vs_p1_ratio",
        "quadrupole_gradient_retention_ratio_min",
        "quadrupole_gradient_retention_ratio_max",
    )),
)
PROVENANCE_FILES = (
    "schema/fieldsolver.schema.json",
    "src/fieldsolver/backends/fem_tet/FemTetBackend.cpp",
    "src/fieldsolver/backends/fem_tet/FemTetBackend.h",
    "src/fieldsolver/backends/fem_tet/TetP2.cpp",
    "src/fieldsolver/backends/fem_tet/TetP2.h",
    "src/fieldsolver/config/FieldSolverConfigLoader.cpp",
    "tests/config/test_fieldsolver_config_loader.cpp",
    "tests/physics/fieldsolver/test_fieldsolver_contracts.cpp",
    "validation/docs/p2_tet_fem.md",
    "validation/scripts/fieldsolver/tests/test_p2_cpp_validation.py",
)


def git_value(*args: str) -> str:
    return __import__("subprocess").check_output(
        ["git", *args], cwd=ROOT, text=True).strip()


def pv04_limits() -> dict[str, tuple[str, float]]:
    thresholds = json.loads(PHYSICAL_THRESHOLDS.read_text(encoding="utf-8"))
    return {
        f"rz_{metric}": (rule["comparator"], float(rule["limit"]))
        for metric, rule in thresholds["cases"]["PV-04"].items()
        if metric in ("phi_nLinf", "E_rel_L2") and rule.get("gated", True)
    }


def metric_lookup(rows: list[dict[str, Any]]) -> dict[tuple[str, str], dict[str, Any]]:
    return {(row["case"], row["metric"]): row for row in rows}


def required_metrics_pass(
    lookup: dict[tuple[str, str], dict[str, Any]],
    case: str,
    metrics: tuple[str, ...],
) -> bool:
    return all(
        (row := lookup.get((case, metric))) is not None
        and math.isfinite(float(row["value"]))
        and row["status"] == "PASS"
        for metric in metrics
    )


def classify(rows: list[dict[str, Any]]) -> str:
    lookup = metric_lookup(rows)
    if not all(required_metrics_pass(lookup, case, metrics)
               for case, metrics in PROMOTION_REQUIREMENTS):
        return DECISIONS[1]
    return DECISIONS[0]


def unique_axis(values: np.ndarray) -> list[float]:
    axis = sorted(set(float(value) for value in values))
    if len(axis) == 1:
        scale = max(abs(axis[0]), 1.0)
        axis.append(axis[0] + 1e-12 * scale)
    return axis


def output_spec(identifier: str, path: Path, points: np.ndarray) -> dict[str, Any]:
    return {
        "id": identifier,
        "kind": "cartesian_field_array",
        "path": str(path),
        "grid": {
            "x_m": unique_axis(points[:, 0]),
            "y_m": unique_axis(points[:, 1]),
            "z_m": unique_axis(points[:, 2]),
        },
    }


def segment_quadrature(
    mesh_path: Path,
    start: np.ndarray,
    end: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    mesh = load_gmsh_tet_mesh(mesh_path).skfem_mesh()
    finder = mesh.element_finder()
    dense_t = np.linspace(0.0, 1.0, 8193)
    dense_points = start[None, :] + dense_t[:, None] * (end - start)[None, :]
    indices = finder(*dense_points.T)
    breaks = [0.0, 1.0]
    for index in np.flatnonzero(np.diff(indices) != 0):
        left = float(dense_t[index])
        right = float(dense_t[index + 1])
        left_tet = int(indices[index])
        for _ in range(48):
            midpoint = 0.5 * (left + right)
            point = start + midpoint * (end - start)
            located = int(finder(
                np.asarray([point[0]]),
                np.asarray([point[1]]),
                np.asarray([point[2]]),
            )[0])
            if located == left_tet:
                left = midpoint
            else:
                right = midpoint
        breaks.append(0.5 * (left + right))
    breaks = np.asarray(sorted(set(breaks)))
    left = breaks[:-1]
    right = breaks[1:]
    midpoint = 0.5 * (left + right)
    half = 0.5 * (right - left)
    gauss = 1.0 / math.sqrt(3.0)
    gauss_t = np.column_stack([midpoint - half * gauss, midpoint + half * gauss]).ravel()
    gauss_points = start[None, :] + gauss_t[:, None] * (end - start)[None, :]
    midpoint_points = start[None, :] + midpoint[:, None] * (end - start)[None, :]
    return gauss_points, midpoint_points, half, end - start


def conservative_point_sets(
    mesh_path: Path,
    quadrupole: bool,
) -> tuple[dict[str, np.ndarray], dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]]:
    if quadrupole:
        start = np.asarray([-0.0020, 0.0003, 0.01037])
        end = np.asarray([0.0020, 0.0003, 0.01037])
        loop = [
            np.asarray([-0.0015, -0.0012, 0.01037]),
            np.asarray([0.0015, -0.0012, 0.01037]),
            np.asarray([0.0015, 0.0012, 0.01037]),
            np.asarray([-0.0015, 0.0012, 0.01037]),
        ]
    else:
        start = np.asarray([0.0121, 0.0003, 0.02017])
        end = np.asarray([0.0179, 0.0003, 0.02017])
        loop = [
            np.asarray([0.0130, -0.0017, 0.02017]),
            np.asarray([0.0170, -0.0017, 0.02017]),
            np.asarray([0.0170, 0.0017, 0.02017]),
            np.asarray([0.0130, 0.0017, 0.02017]),
        ]
    segments: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {
        "path": segment_quadrature(mesh_path, start, end)
    }
    sets: dict[str, np.ndarray] = {}
    for index in range(4):
        segments[f"loop_{index}"] = segment_quadrature(
            mesh_path, loop[index], loop[(index + 1) % 4])
    for name, (gauss_points, midpoint_points, _half, _delta) in segments.items():
        sets[name] = np.vstack([gauss_points, midpoint_points, start, end])
    return sets, segments


def extract_points(path: Path, points: np.ndarray) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    with h5py.File(path, "r") as handle:
        axes = [np.asarray(handle[name], dtype=float) for name in ("x", "y", "z")]
        ix = np.asarray([int(np.argmin(np.abs(axes[0] - value))) for value in points[:, 0]])
        iy = np.asarray([int(np.argmin(np.abs(axes[1] - value))) for value in points[:, 1]])
        iz = np.asarray([int(np.argmin(np.abs(axes[2] - value))) for value in points[:, 2]])
        if (
            np.max(np.abs(axes[0][ix] - points[:, 0])) > 1e-14
            or np.max(np.abs(axes[1][iy] - points[:, 1])) > 1e-14
            or np.max(np.abs(axes[2][iz] - points[:, 2])) > 1e-14
        ):
            raise RuntimeError(f"{path}: requested point is absent from output axes")
        valid = np.asarray(handle["valid_mask"])[ix, iy, iz].astype(bool)
        if not np.all(valid):
            raise RuntimeError(f"{path}: one or more requested points are invalid")
        values = {
            name: np.asarray(handle[name])[ix, iy, iz]
            for name in ("phi", "Ex", "Ey", "Ez")
        }
        metadata = {
            key: value.item() if hasattr(value, "item") else value
            for key, value in handle.attrs.items()
        }
    return values, metadata


def run_cpp_case(
    executable: Path,
    case_dir: Path,
    mesh: Path,
    boundaries: dict[str, float],
    primary: np.ndarray,
    quadrupole: bool,
    timeout_s: float,
    include_conservative: bool = True,
) -> tuple[dict[str, np.ndarray], dict[str, Any], dict[str, float]]:
    case_dir.mkdir(parents=True, exist_ok=True)
    conservative, segment_data = (
        conservative_point_sets(mesh, quadrupole)
        if include_conservative else ({}, {}))
    outputs = [output_spec("primary", case_dir / "primary.h5", primary)]
    outputs.extend(
        output_spec(name, case_dir / f"{name}.h5", points)
        for name, points in conservative.items()
    )
    electrodes = [
        {"id": name, "physical_group": name}
        for name in boundaries
    ]
    config = {
        "fieldsolver": {
            "backend": "fem_tet",
            "element_order": 2,
            "geometry": {
                "source": "inline",
                "type": "imported_mesh",
                "mesh_file": str(mesh.resolve()),
                "electrodes": electrodes,
            },
            "boundaries": [
                {"target": name, "type": "dirichlet", "potential_V": value}
                for name, value in boundaries.items()
            ],
            "outputs": outputs,
            "numerics": {
                "tolerance": 1e-10,
                "max_iterations": 30000,
                "preconditioner": "jacobi",
                "maximum_dofs": 400000,
                "maximum_matrix_bytes": 8000000000,
            },
        }
    }
    config_path = case_dir / "config.json"
    config_path.write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
    for output in config["fieldsolver"]["outputs"]:
        Path(output["path"]).unlink(missing_ok=True)
    completed = run_command(
        [str(executable.resolve()), "--config", str(config_path.resolve())],
        cwd=ROOT,
        stdout=case_dir / "stdout.log",
        stderr=case_dir / "stderr.log",
        timeout_s=timeout_s,
        env={
            **os.environ,
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
        },
    )
    if completed.timed_out:
        raise RuntimeError(f"{case_dir.name}: FieldSolver timed out after {timeout_s}s")
    if completed.returncode != 0:
        raise RuntimeError(
            f"{case_dir.name}: production FieldSolver exited with "
            f"{completed.returncode}; see {completed.stderr}"
        )
    primary_values, metadata = extract_points(case_dir / "primary.h5", primary)
    integrals: dict[str, tuple[float, float, float]] = {}
    for name, points in conservative.items():
        values, _ = extract_points(case_dir / f"{name}.h5", points)
        gauss_points, midpoint_points, half, delta = segment_data[name]
        gauss_count = gauss_points.shape[0]
        midpoint_count = midpoint_points.shape[0]
        electric = np.column_stack([values[key] for key in ("Ex", "Ey", "Ez")])
        gauss_line = (electric[:gauss_count] @ delta).reshape(-1, 2)
        midpoint_line = (
            electric[gauss_count:gauss_count + midpoint_count] @ delta)
        gauss_integral = -float(np.sum(half[:, None] * gauss_line))
        midpoint_integral = -float(np.sum(2.0 * half * midpoint_line))
        endpoint = float(values["phi"][-1] - values["phi"][-2])
        integrals[name] = (gauss_integral, midpoint_integral, endpoint)
    conservative_metrics = {"fieldsolver_wall_seconds": completed.seconds}
    if integrals:
        path_work, path_midpoint, endpoint = integrals["path"]
        loop_work = sum(integrals[f"loop_{index}"][0] for index in range(4))
        loop_midpoint = sum(integrals[f"loop_{index}"][1] for index in range(4))
        conservative_metrics.update({
            "path_work_endpoint_error_V": abs(path_work - endpoint),
            "path_work_integration_error_V": abs(path_work - path_midpoint),
            "closed_loop_circulation_V": abs(loop_work),
            "closed_loop_integration_error_V": abs(loop_work - loop_midpoint),
        })
    return primary_values, metadata, conservative_metrics


def write_affine_cube_mesh(path: Path) -> None:
    points = np.asarray([
        [0.0, 0.0, 0.0], [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0], [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0], [0.0, 1.0, 1.0],
    ])
    tets = np.asarray([
        [0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6],
        [0, 7, 4, 6], [0, 4, 5, 6], [0, 5, 1, 6],
    ])
    bottom = np.asarray([[0, 2, 1], [0, 3, 2]])
    top = np.asarray([[4, 5, 6], [4, 6, 7]])
    meshio.write(
        path,
        meshio.Mesh(
            points,
            [("triangle", bottom), ("triangle", top), ("tetra", tets)],
            cell_data={
                "gmsh:physical": [
                    np.full(bottom.shape[0], 1),
                    np.full(top.shape[0], 2),
                    np.full(tets.shape[0], 3),
                ],
                "gmsh:geometrical": [
                    np.full(bottom.shape[0], 1),
                    np.full(top.shape[0], 2),
                    np.full(tets.shape[0], 3),
                ],
            },
            field_data={
                "bottom_surface": np.asarray([1, 2]),
                "top_surface": np.asarray([2, 2]),
                "volume": np.asarray([3, 3]),
            },
        ),
        file_format="gmsh22",
        binary=False,
    )


def run_affine_case(
    executable: Path,
    case_dir: Path,
    timeout_s: float,
) -> tuple[dict[str, float], dict[str, float], list[dict[str, float]], dict[str, Any]]:
    case_dir.mkdir(parents=True, exist_ok=True)
    mesh = case_dir / "affine_cube.msh"
    write_affine_cube_mesh(mesh)
    axis = np.asarray([0.13, 0.31, 0.57, 0.79])
    points = np.asarray([[x, y, z] for z in axis for y in axis for x in axis])
    cpp, metadata, _ = run_cpp_case(
        executable, case_dir, mesh,
        {"bottom_surface": 0.0, "top_surface": 1.0},
        points, False, timeout_s, include_conservative=False)
    reference_phi, reference_electric, tet_indices = evaluate_solution(
        solve_dirichlet_laplace(
            load_gmsh_tet_mesh(mesh), 2,
            {"bottom_surface": 0.0, "top_surface": 1.0}),
        points,
    )
    cpp_electric = np.column_stack([cpp[name] for name in ("Ex", "Ey", "Ez")])
    parity = {
        "phi_relative_error": float(
            np.linalg.norm(cpp["phi"] - reference_phi)
            / max(np.linalg.norm(reference_phi), 1e-30)),
        "E_relative_error": float(
            np.linalg.norm(cpp_electric - reference_electric)
            / max(np.linalg.norm(reference_electric), 1e-30)),
    }
    path = np.asarray([[0.31, 0.57, z] for z in axis])
    path_values, _ = extract_points(case_dir / "primary.h5", path)
    path_work = -float(np.trapz(path_values["Ez"], axis))
    endpoint = float(path_values["phi"][-1] - path_values["phi"][0])
    loop = np.asarray([
        [0.13, 0.31, 0.31], [0.79, 0.31, 0.31],
        [0.79, 0.57, 0.31], [0.13, 0.57, 0.31],
    ])
    loop_values, _ = extract_points(case_dir / "primary.h5", loop)
    loop_field = np.column_stack(
        [loop_values[name] for name in ("Ex", "Ey", "Ez")])
    circulation = 0.0
    for index in range(4):
        delta = loop[(index + 1) % 4] - loop[index]
        circulation += 0.5 * float(
            (loop_field[index] + loop_field[(index + 1) % 4]) @ delta)
    conservative = {
        "path_work_endpoint_error_V": abs(path_work - endpoint),
        "closed_loop_circulation_V": abs(circulation),
    }
    per_point = [{
        "point_index": index,
        "x_m": float(point[0]), "y_m": float(point[1]), "z_m": float(point[2]),
        "original_tetrahedron_index": int(tet_indices[index]),
        "cpp_phi_V": float(cpp["phi"][index]),
        "reference_phi_V": float(reference_phi[index]),
        "cpp_Ex_V_per_m": float(cpp["Ex"][index]),
        "cpp_Ey_V_per_m": float(cpp["Ey"][index]),
        "cpp_Ez_V_per_m": float(cpp["Ez"][index]),
        "reference_Ex_V_per_m": float(reference_electric[index, 0]),
        "reference_Ey_V_per_m": float(reference_electric[index, 1]),
        "reference_Ez_V_per_m": float(reference_electric[index, 2]),
    } for index, point in enumerate(points)]
    return parity, conservative, per_point, metadata


def compare_fieldarrays(lhs: Path, rhs: Path) -> float:
    maximum = 0.0
    with h5py.File(lhs, "r") as left, h5py.File(rhs, "r") as right:
        for name in ("x", "y", "z", "valid_mask", "phi", "Ex", "Ey", "Ez"):
            a = np.asarray(left[name])
            b = np.asarray(right[name])
            if a.shape != b.shape:
                return math.inf
            if not np.array_equal(np.isfinite(a), np.isfinite(b)):
                return math.inf
            if name == "valid_mask":
                if not np.array_equal(a, b):
                    return math.inf
            else:
                maximum = max(maximum, float(np.nanmax(np.abs(a - b))))
    return maximum


def run_p1_compatibility(
    executable: Path,
    case_dir: Path,
    source: Path,
    timeout_s: float,
) -> tuple[dict[str, float], dict[str, Any]]:
    case_dir.mkdir(parents=True, exist_ok=True)
    source = source.resolve()
    accepted_config = source / "PV-04/PV-04.tet_fem/config/PV-04.tet_fem.json"
    accepted_output = source / "PV-04/field/tet_fem.h5"
    base = json.loads(accepted_config.read_text(encoding="utf-8"))
    outputs: list[Path] = []
    for label, explicit in (("omitted", False), ("explicit", True)):
        config = json.loads(json.dumps(base))
        if explicit:
            config["fieldsolver"]["element_order"] = 1
        else:
            config["fieldsolver"].pop("element_order", None)
        output = case_dir / f"{label}.h5"
        config["fieldsolver"]["outputs"][0]["path"] = str(output.resolve())
        config_path = case_dir / f"{label}.json"
        config_path.write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
        output.unlink(missing_ok=True)
        completed = run_command(
            [str(executable.resolve()), "--config", str(config_path.resolve())],
            cwd=ROOT,
            stdout=case_dir / f"{label}.stdout.log",
            stderr=case_dir / f"{label}.stderr.log",
            timeout_s=timeout_s,
            env={**os.environ, "OMP_NUM_THREADS": "1"},
        )
        if completed.timed_out or completed.returncode != 0 or not output.exists():
            raise RuntimeError(f"P1 {label} compatibility run failed")
        outputs.append(output)
    metrics = {
        "omitted_vs_explicit_max_abs": compare_fieldarrays(outputs[0], outputs[1]),
        "accepted_baseline_max_abs": compare_fieldarrays(outputs[0], accepted_output),
    }
    return metrics, {
        "accepted_artifact": str(accepted_output.relative_to(ROOT)),
        "accepted_artifact_sha256": sha256_file(accepted_output),
        "omitted_sha256": sha256_file(outputs[0]),
        "explicit_sha256": sha256_file(outputs[1]),
    }


def parity_metrics(
    mesh: Path,
    boundaries: dict[str, float],
    points: np.ndarray,
    cpp: dict[str, np.ndarray],
) -> tuple[dict[str, float], np.ndarray, np.ndarray, np.ndarray]:
    solution = solve_dirichlet_laplace(
        load_gmsh_tet_mesh(mesh), 2, boundaries)
    reference_phi, reference_electric, tet_indices = evaluate_solution(solution, points)
    cpp_electric = np.column_stack([cpp[name] for name in ("Ex", "Ey", "Ez")])
    phi_delta = cpp["phi"] - reference_phi
    field_delta = cpp_electric - reference_electric
    return {
        "phi_relative_error": float(
            np.linalg.norm(phi_delta) / max(np.linalg.norm(reference_phi), 1e-30)),
        "phi_max_abs_error_V": float(np.max(np.abs(phi_delta))),
        "E_relative_error": float(
            np.linalg.norm(field_delta) / max(np.linalg.norm(reference_electric), 1e-30)),
        "E_max_abs_error_V_per_m": float(np.max(np.abs(field_delta))),
    }, reference_phi, reference_electric, tet_indices


def add_rows(
    rows: list[dict[str, Any]],
    case: str,
    metrics: dict[str, float],
    limits: dict[str, tuple[str, float]] | None = None,
) -> None:
    limits = limits or {}
    for metric, value in sorted(metrics.items()):
        comparator, limit = limits.get(metric, ("diag", math.nan))
        status = "DIAG"
        if comparator == "max":
            status = "PASS" if math.isfinite(value) and value <= limit else "FAIL"
        elif comparator == "min":
            status = "PASS" if math.isfinite(value) and value >= limit else "FAIL"
        elif comparator == "finite":
            status = "PASS" if math.isfinite(value) else "FAIL"
        rows.append({
            "case": case,
            "metric": metric,
            "value": float(value),
            "comparator": comparator,
            "limit": limit,
            "status": status,
        })


def metadata_metrics(metadata: dict[str, Any]) -> dict[str, float]:
    keys = (
        "fem_vertex_dofs",
        "fem_edge_dofs",
        "fem_total_dofs",
        "fem_matrix_nonzeros",
        "solver_iterations",
        "solver_relative_residual",
        "solver_absolute_residual",
        "assembly_seconds",
        "solve_seconds",
        "field_sampling_seconds",
        "peak_rss_mib",
        "estimated_matrix_storage_bytes",
    )
    return {key: float(metadata[key]) for key in keys}


def run(args: argparse.Namespace) -> int:
    args.fieldsolver = args.fieldsolver.resolve()
    args.source = args.source.resolve()
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    manifest_cases: dict[str, Any] = {}
    annular = annular_points()
    per_point: list[dict[str, Any]] = []
    affine_per_point: list[dict[str, Any]] = []
    physical_limits = {
        "phi_nLinf": ("max", 0.005),
        "E_rel_L2": ("max", 0.015),
        "charge_rel_error_radius_1": ("max", 0.02),
        "charge_rel_error_radius_2": ("max", 0.02),
        "charge_radius_consistency": ("max", 0.02),
        "Er_azimuthal_rel_range": ("max", 0.01),
        "Etheta_rel_max": ("max", 0.01),
        "Ez_azimuthal_abs_range": ("max", 0.01),
        **pv04_limits(),
    }
    parity_limits = {
        key: ("max", value) for key, value in PARITY_LIMITS.items()
    }
    conservative_limits = {
        "path_work_endpoint_error_V": ("max", 1e-8),
        "closed_loop_circulation_V": ("max", 1e-8),
    }
    resource_limits = {
        metric: ("finite", math.nan)
        for metric in metadata_metrics({
            "fem_vertex_dofs": 0, "fem_edge_dofs": 0, "fem_total_dofs": 0,
            "fem_matrix_nonzeros": 0, "solver_iterations": 0,
            "solver_relative_residual": 0, "solver_absolute_residual": 0,
            "assembly_seconds": 0, "solve_seconds": 0,
            "field_sampling_seconds": 0, "peak_rss_mib": 0,
            "estimated_matrix_storage_bytes": 0,
        })
    }
    affine_parity, affine_conservative, affine_per_point, affine_metadata = (
        run_affine_case(args.fieldsolver, output / "affine", args.case_timeout_s)
    )
    add_rows(rows, "affine.parity", affine_parity, parity_limits)
    add_rows(rows, "affine.conservative", affine_conservative, conservative_limits)
    manifest_cases["affine"] = {
        "mesh": "generated:affine/affine_cube.msh",
        "mesh_sha256": sha256_file(output / "affine/affine_cube.msh"),
        "metadata": affine_metadata,
        "parity": affine_parity,
    }

    p1_metrics, p1_manifest = run_p1_compatibility(
        args.fieldsolver, output / "p1_compatibility",
        args.source, args.case_timeout_s)
    add_rows(rows, "p1.compatibility", p1_metrics, {
        "omitted_vs_explicit_max_abs": ("max", 0.0),
        "accepted_baseline_max_abs": ("max", 0.0),
    })
    manifest_cases["p1_compatibility"] = p1_manifest
    (output / "p2_cpp_p1_compatibility.json").write_text(
        json.dumps(
            {"metrics": p1_metrics, "artifacts": p1_manifest},
            indent=2, sort_keys=True) + "\n",
        encoding="utf-8")

    for label, filename in (
        ("1p50mm", "annular_mesh_1p50mm.msh"),
        ("1p00mm", "annular_mesh_1p00mm.msh"),
    ):
        mesh = args.source / "PV-08/mesh" / filename
        boundaries = {
            "inner_conductor_surface": 1.0,
            "outer_conductor_surface": 0.0,
        }
        cpp, metadata, conservative = run_cpp_case(
            args.fieldsolver, output / label, mesh, boundaries, annular, False,
            args.case_timeout_s)
        parity, reference_phi, reference_electric, tet_indices = parity_metrics(
            mesh, boundaries, annular, cpp)
        reference, analytical_electric = coaxial_solution(
            annular[:, 0], annular[:, 1], 0.01, 0.02, 1.0, 0.0)
        cpp_electric = np.column_stack([cpp[name] for name in ("Ex", "Ey", "Ez")])
        physical = {
            "phi_nLinf": scalar_error_metrics(cpp["phi"], reference)["phi_nLinf"],
            "E_rel_L2": vector_error_metrics(
                cpp_electric, analytical_electric)["E_rel_L2"],
        }
        physical.update(azimuthal_symmetry_metrics(cpp, annular, 1.0))
        physical.update(charge_metrics(cpp, annular, 1.0))
        rz = checked_trilinear_sample(
            args.source / "PV-04/field/rot_fem.h5", annular)
        physical["rz_phi_nLinf"] = scalar_error_metrics(
            cpp["phi"], rz["phi"])["phi_nLinf"]
        physical["rz_E_rel_L2"] = vector_error_metrics(
            cpp_electric,
            np.column_stack([rz[name] for name in ("Ex", "Ey", "Ez")]),
        )["E_rel_L2"]
        add_rows(rows, f"annular.{label}.parity", parity, parity_limits)
        add_rows(rows, f"annular.{label}.physical", physical, physical_limits)
        add_rows(rows, f"annular.{label}.conservative", conservative, conservative_limits)
        add_rows(
            rows, f"annular.{label}.resources",
            metadata_metrics(metadata), resource_limits)
        manifest_cases[label] = {
            "mesh": str(mesh.relative_to(ROOT)),
            "mesh_sha256": sha256_file(mesh),
            "metadata": metadata,
            "parity": parity,
        }
        if label == "1p00mm":
            for index, point in enumerate(annular):
                per_point.append({
                    "point_index": index,
                    "x_m": point[0],
                    "y_m": point[1],
                    "z_m": point[2],
                    "original_tetrahedron_index": int(tet_indices[index]),
                    "cpp_phi_V": float(cpp["phi"][index]),
                    "reference_phi_V": float(reference_phi[index]),
                    "cpp_Ex_V_per_m": float(cpp["Ex"][index]),
                    "cpp_Ey_V_per_m": float(cpp["Ey"][index]),
                    "cpp_Ez_V_per_m": float(cpp["Ez"][index]),
                    "reference_Ex_V_per_m": float(reference_electric[index, 0]),
                    "reference_Ey_V_per_m": float(reference_electric[index, 1]),
                    "reference_Ez_V_per_m": float(reference_electric[index, 2]),
                })

    qpoints = np.vstack([quadrupole_points(), np.asarray([[0.0, 0.0, 0.01037]])])
    qmesh = args.source / "PV-09/mesh/quadrupole_rods.msh"
    accepted_p1 = json.loads(P1_ACCEPTED_SUMMARY.read_text(encoding="utf-8"))[
        "details"]["quadrupole"]["symmetric"]["P1"]
    quadrupole_cases = (
        ("symmetric", {
            "rod_x_pos_surface": 1.0,
            "rod_x_neg_surface": 1.0,
            "rod_y_pos_surface": -1.0,
            "rod_y_neg_surface": -1.0,
        }),
        ("perturbed", {
            "rod_x_pos_surface": 1.02,
            "rod_x_neg_surface": 1.0,
            "rod_y_pos_surface": -1.0,
            "rod_y_neg_surface": -1.0,
        }),
    )
    for label, boundaries in quadrupole_cases:
        cpp, metadata, conservative = run_cpp_case(
            args.fieldsolver, output / label, qmesh, boundaries, qpoints, True,
            args.case_timeout_s)
        parity, _, _, _ = parity_metrics(qmesh, boundaries, qpoints, cpp)
        metrics = quadrupole_coefficients(cpp, qpoints)
        if label == "symmetric":
            metrics.update(quadrupole_symmetry_metrics(cpp, qpoints))
            center = qpoints.shape[0] - 1
            electric = np.column_stack([cpp[name] for name in ("Ex", "Ey", "Ez")])
            scale = max(float(np.sqrt(np.mean(np.sum(electric * electric, axis=1)))), 1e-30)
            metrics["central_unwanted_dipole"] = float(
                np.linalg.norm(electric[center]) / scale)
            metrics["quadrupole_gradient_coefficient_V_per_m2"] = float(
                np.linalg.lstsq(
                    np.column_stack([
                        qpoints[:, 0]**2 - qpoints[:, 1]**2,
                        qpoints[:, 0], qpoints[:, 1], np.ones(qpoints.shape[0]),
                    ]),
                    cpp["phi"],
                    rcond=None,
                )[0][0])
            metrics["phi_symmetry_vs_p1_ratio"] = (
                metrics["quadrupole_phi_symmetry_linf"]
                / accepted_p1["quadrupole_phi_symmetry_linf"])
            metrics["field_symmetry_vs_p1_ratio"] = (
                metrics["quadrupole_field_symmetry_linf"]
                / accepted_p1["quadrupole_field_symmetry_linf"])
            metrics["central_dipole_vs_p1_ratio"] = (
                metrics["central_unwanted_dipole"]
                / accepted_p1["central_unwanted_dipole"])
            gradient_retention = abs(
                metrics["quadrupole_gradient_coefficient_V_per_m2"]
                / accepted_p1["quadrupole_gradient_coefficient_V_per_m2"])
            metrics["quadrupole_gradient_retention_ratio_min"] = gradient_retention
            metrics["quadrupole_gradient_retention_ratio_max"] = gradient_retention
            limits = {
                "quadrupole_phi_symmetry_linf": ("finite", math.nan),
                "quadrupole_field_symmetry_linf": ("finite", math.nan),
                "central_unwanted_dipole": ("finite", math.nan),
                "quadrupole_gradient_coefficient_V_per_m2": ("finite", math.nan),
                "phi_symmetry_vs_p1_ratio": ("max", 1.10),
                "field_symmetry_vs_p1_ratio": ("max", 1.10),
                "central_dipole_vs_p1_ratio": ("max", 1.10),
                "quadrupole_gradient_retention_ratio_min": ("min", 0.90),
                "quadrupole_gradient_retention_ratio_max": ("max", 1.10),
            }
        else:
            metrics["asymmetry_retention_ratio_min"] = metrics[
                "asymmetry_retention_ratio"]
            metrics["asymmetry_retention_ratio_max"] = metrics[
                "asymmetry_retention_ratio"]
            limits = {
                "asymmetry_retention_ratio_min": ("min", 0.90),
                "asymmetry_retention_ratio_max": ("max", 1.10),
            }
        add_rows(rows, f"quadrupole.{label}.parity", parity, parity_limits)
        add_rows(rows, f"quadrupole.{label}.physical", metrics, limits)
        add_rows(rows, f"quadrupole.{label}.conservative", conservative, conservative_limits)
        add_rows(
            rows, f"quadrupole.{label}.resources",
            metadata_metrics(metadata), resource_limits)
        manifest_cases[label] = {
            "mesh": str(qmesh.relative_to(ROOT)),
            "mesh_sha256": sha256_file(qmesh),
            "metadata": metadata,
            "parity": parity,
        }

    decision = classify(rows)

    with (output / "p2_cpp_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("case", "metric", "value", "comparator", "limit", "status"))
        writer.writeheader()
        writer.writerows(rows)
    resource_rows = [row for row in rows if row["case"].endswith(".resources")]
    with (output / "p2_cpp_resource_report.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("case", "metric", "value", "comparator", "limit", "status"))
        writer.writeheader()
        writer.writerows(resource_rows)
    (output / "p2_cpp_summary.json").write_text(
        json.dumps({"decision": decision, "results": rows}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8")
    with (output / "p2_cpp_1p00mm_per_point.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=tuple(per_point[0]))
        writer.writeheader()
        writer.writerows(per_point)
    with (output / "p2_cpp_affine_per_point.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=tuple(affine_per_point[0]))
        writer.writeheader()
        writer.writerows(affine_per_point)
    embedded_hashes: dict[str, str] = {}
    for path in sorted(output.rglob("*.h5")):
        with h5py.File(path, "r") as handle:
            embedded_hashes[str(path.relative_to(output))] = str(handle.attrs["git_hash"])
    embedded_values = set(embedded_hashes.values())
    if len(embedded_values) != 1:
        raise RuntimeError(f"FieldArray git_hash values differ: {embedded_values}")
    embedded_git_hash = next(iter(embedded_values))
    source_commit_full = git_value("rev-parse", "HEAD")
    if not source_commit_full.startswith(embedded_git_hash):
        raise RuntimeError(
            f"binary git hash {embedded_git_hash} does not match {source_commit_full}")
    binary_sha256 = sha256_file(args.fieldsolver)
    manifest = {
        "schema_version": 1,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "source_commit": embedded_git_hash,
        "source_commit_full": source_commit_full,
        "source_dirty": bool(git_value("status", "--porcelain")),
        "fieldsolver": str(args.fieldsolver.relative_to(ROOT)),
        "fieldsolver_sha256": binary_sha256,
        "executed_binary_sha256": binary_sha256,
        "fieldarray_git_hashes": embedded_hashes,
        "runner": str(Path(__file__).relative_to(ROOT)),
        "runner_sha256": sha256_file(Path(__file__)),
        "source_files": {
            relative: sha256_file(ROOT / relative)
            for relative in PROVENANCE_FILES
        },
        "versions": {
            "python": sys.version,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "scikit_fem": skfem.__version__,
            "meshio": meshio.__version__,
        },
        "cases": manifest_cases,
        "decision": decision,
    }
    (output / "p2_cpp_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    failures = [row for row in rows if row["status"] == "FAIL"]
    lines = [
        "# Production P2-A Validation",
        "",
        f"Decision: `{decision}`",
        "",
        "P2 uses a quadratic potential basis on straight-sided linear tetrahedral geometry.",
        "",
        "## Failed gates",
        "",
    ]
    lines.extend(
        f"- `{row['case']}.{row['metric']}`: {row['value']:.12g} "
        f"(limit {row['limit']:.12g})"
        for row in failures
    )
    if not failures:
        lines.append("- None.")
    lines.extend([
        "",
        "## Results",
        "",
        "| Case | Metric | Value | Limit | Status |",
        "|---|---|---:|---:|---|",
    ])
    lines.extend(
        f"| {row['case']} | {row['metric']} | {row['value']:.12g} | "
        f"{row['limit'] if math.isfinite(row['limit']) else ''} | {row['status']} |"
        for row in rows
    )
    lines.extend(["", decision, ""])
    (output / "p2_cpp_report.md").write_text("\n".join(lines), encoding="utf-8")
    print(decision)
    return 0 if decision != DECISIONS[2] else 1


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--fieldsolver", type=Path, default=ROOT / "build/src/fieldsolver")
    parser.add_argument(
        "--source",
        type=Path,
        default=ROOT / "validation/runs/4B2_final_correction_release")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "validation/runs/p2_cpp_validation")
    parser.add_argument("--case-timeout-s", type=float, default=1800.0)
    return parser.parse_args()


if __name__ == "__main__":
    raise SystemExit(run(parse_args()))
