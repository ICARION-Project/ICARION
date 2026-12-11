#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Aggregate the production P2-B electrostatics evidence campaign."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import time
from dataclasses import replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import h5py
import meshio
import numpy as np
from p2_fem_reference import (
    EPSILON_0_F_PER_M,
    barycentric_coordinates,
    evaluate_solution,
    load_gmsh_tet_mesh,
    solve_dirichlet_laplace,
    solve_electrostatic,
)
from physical_validation import checked_trilinear_sample, load_trajectory_hdf5
from run_fieldsolver_physical_validation import (
    RELEASE_EXPECTED_SUBCASES,
    run_command,
)
from test_suite_evidence import read_receipt

ROOT = Path(__file__).resolve().parents[3]
DECISIONS = (
    "P2_FULL_PHYSICS_PROMOTION_CANDIDATE",
    "P2_FULL_PHYSICS_PROMISING_BUT_NOT_READY",
    "P2_FULL_PHYSICS_REJECTED",
)
EZ_DIRECT_PARITY_CASES = tuple(
    f"P2-B.functional.Ez_direct_parity.{case}.{level}"
    for case in ("PV-04", "PV-06.+Q", "PV-06.-Q")
    for level in ("1p50mm", "1p00mm")
)
PROBE_IDS = ("pv01", "pv02", "pv04", "pv05", "pv06", "pv07", "pv10")
FUNCTIONAL_CASES = (
    "P2-B.functional.affine_exactness",
    "P2-B.functional.neumann",
    "P2-B.functional.floating_voltage_equipotential",
    "P2-B.functional.floating_charge",
    "P2-B.functional.floating_sign_reversal",
    "P2-B.functional.direct_superposition",
    "P2-B.functional.runtime_composition",
    "P2-B.functional.independent_neumann_parity",
    "P2-B.functional.independent_floating_zero_parity",
    "P2-B.functional.independent_floating_positive_parity",
    "P2-B.functional.independent_floating_negative_parity",
    "P2-B.functional.independent_direct_combined_parity",
    "P2-B.functional.independent_superposition_parity",
    "P2-B.functional.p1_regression",
    "P2-B.functional.quadrupole_runtime_parity.level_1",
    "P2-B.functional.quadrupole_runtime_parity.level_2",
    "P2-B.functional.quadrupole_runtime_parity.level_3",
    *EZ_DIRECT_PARITY_CASES,
    "P2-B.functional.process_and_provenance",
    "P2-B.functional.python_tests",
    "P2-B.functional.cpp_tests",
)
EZ_PARITY_BARYCENTRIC_MARGIN = 0.10
EZ_FACE_BARYCENTRIC_TOLERANCE = 1e-10
PV10_REQUIRED_CASES = (
    "PV-10.unit.dt",
    "PV-10.unit.dt_half",
    "PV-10.scale_0p4.dt",
    "PV-10.scale_0p4.dt_half",
)
PENDING_QUANTITATIVE_FAILURES = (
    "P2-B.accuracy.quadrupole_trajectory.level_1",
    "P2-B.accuracy.quadrupole_trajectory.level_2",
    "P2-B.accuracy.quadrupole_trajectory.level_3",
    "P2-B.accuracy.quadrupole_trajectory.refinement",
    "PV-08.rot_fd_refinement",
    "PV-08.rot_fem_refinement",
    "PV-08.tet_fem_refinement",
)
PHYSICAL_EXPECTED = (
    *RELEASE_EXPECTED_SUBCASES,
    "PV-04.tet_fem",
    "PV-05.tet_fem.+g",
    "PV-05.tet_fem.-g",
    "PV-06.floating_q_tet_fem.+Q",
    "PV-06.floating_q_tet_fem.-Q",
    "PV-10.default_tolerance_diagnostic",
)
PROVENANCE_FILES = (
    "src/fieldsolver/backends/fem_tet/FemTetBackend.cpp",
    "src/fieldsolver/backends/fem_tet/TetP2.cpp",
    "src/fieldsolver/backends/fem_tet/TetP2.h",
    "tests/physics/fieldsolver/test_fieldsolver_contracts.cpp",
    "validation/scripts/fieldsolver/p2_fem_reference.py",
    "validation/scripts/fieldsolver/run_fieldsolver_physical_validation.py",
    "validation/scripts/fieldsolver/run_p2_b_evidence.py",
    "validation/scripts/fieldsolver/tests/test_p2_b_evidence.py",
    "validation/scripts/fieldsolver/tests/test_p2_fem_reference.py",
    "validation/docs/p2_tet_fem.md",
    "validation/fieldsolver/physical_validation_thresholds.json",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_results(inputs: list[Path]) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    for source in inputs:
        path = source / "summary.json"
        payload = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(payload, list):
            raise ValueError(f"{path}: expected a result list")
        for result in payload:
            result = dict(result)
            result["evidence_root"] = str(source.relative_to(ROOT))
            results.append(result)
    return results


def classify(results: list[dict[str, Any]]) -> str:
    by_case = {str(result["case"]): result for result in results}
    required_cases = (*FUNCTIONAL_CASES, *PV10_REQUIRED_CASES)
    if any(case not in by_case for case in required_cases):
        return DECISIONS[2]
    for case in required_cases:
        result = by_case[case]
        if result.get("status") != "PASS":
            return DECISIONS[2]
        metrics = result.get("metrics", {})
        required_metrics = (
            set(result.get("limits", {})) if case in PV10_REQUIRED_CASES
            else set(metrics)
        )
        if not required_metrics or any(
            metric not in metrics
            or not math.isfinite(float(metrics[metric]))
            for metric in required_metrics
        ):
            return DECISIONS[2]
    failures = [
        result for result in results
        if result.get("status") == "FAIL" and result.get("case") not in FUNCTIONAL_CASES
    ]
    for result in failures:
        case = str(result.get("case", ""))
        metrics = result.get("metrics", {})
        limits = result.get("limits", {})
        if (
            case not in PENDING_QUANTITATIVE_FAILURES
            or not metrics
            or any(
                metric not in metrics
                or not math.isfinite(float(metrics[metric]))
                for metric in limits
            )
            or any(not math.isfinite(float(value)) for value in metrics.values())
        ):
            return DECISIONS[2]
    return DECISIONS[1] if failures else DECISIONS[0]


def result_row(
    case: str,
    status: str,
    metrics: dict[str, float],
    limits: dict[str, float] | None = None,
    reason: str = "",
    artifacts: dict[str, str] | None = None,
) -> dict[str, Any]:
    return {
        "case": case,
        "status": status,
        "reason": reason,
        "seconds": 0.0,
        "metrics": metrics,
        "limits": limits or {},
        "artifacts": artifacts or {},
    }


def field_grid(path: Path) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    with h5py.File(path, "r") as handle:
        axes = [np.asarray(handle[name], dtype=float) for name in ("x", "y", "z")]
        grid = np.stack(
            np.meshgrid(*axes, indexing="ij"), axis=-1).reshape((-1, 3))
        values = {
            name: np.asarray(handle[name], dtype=float).reshape(-1)
            for name in ("phi", "Ex", "Ey", "Ez")
        }
        values["valid_mask"] = np.asarray(
            handle["valid_mask"], dtype=np.uint8).reshape(-1)
    return grid, values


def write_point_evidence(output: Path, inputs: dict[str, Path]) -> None:
    rows: list[dict[str, Any]] = []
    for label, path in inputs.items():
        points, values = field_grid(path)
        if label.startswith("neumann"):
            derivative = -750.0 if label.endswith("+g") else 750.0
            reference_phi = derivative * points[:, 2]
            reference_e = np.column_stack(
                [np.zeros(points.shape[0]), np.zeros(points.shape[0]),
                 np.full(points.shape[0], -derivative)])
        else:
            voltage = 0.75 if label.endswith("+Q") else -0.75
            radius = np.hypot(points[:, 0], points[:, 1])
            safe_radius = np.where(radius > 0.0, radius, 1.0)
            reference_phi = voltage * np.log(0.02 / safe_radius) / np.log(2.0)
            radial = voltage / (safe_radius * np.log(2.0))
            reference_e = np.column_stack(
                [radial * points[:, 0] / safe_radius,
                 radial * points[:, 1] / safe_radius,
                 np.zeros(points.shape[0])])
        for index, point in enumerate(points):
            if not values["valid_mask"][index]:
                continue
            rows.append({
                "case": label,
                "point_index": index,
                "x_m": point[0],
                "y_m": point[1],
                "z_m": point[2],
                "phi_V": values["phi"][index],
                "reference_phi_V": reference_phi[index],
                "Ex_V_per_m": values["Ex"][index],
                "Ey_V_per_m": values["Ey"][index],
                "Ez_V_per_m": values["Ez"][index],
                "reference_Ex_V_per_m": reference_e[index, 0],
                "reference_Ey_V_per_m": reference_e[index, 1],
                "reference_Ez_V_per_m": reference_e[index, 2],
            })
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=tuple(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_superposition(output: Path, root: Path) -> None:
    paths = {
        "A": root / "PV-07/field/basis_A.h5",
        "B": root / "PV-07/field/basis_B.h5",
        "C": root / "PV-07/field/direct_C.h5",
    }
    points, direct = field_grid(paths["C"])
    _, basis_a = field_grid(paths["A"])
    _, basis_b = field_grid(paths["B"])
    rows = []
    for index, point in enumerate(points):
        row: dict[str, Any] = {
            "point_index": index,
            "x_m": point[0],
            "y_m": point[1],
            "z_m": point[2],
            "valid": int(direct["valid_mask"][index]),
        }
        for name in ("phi", "Ex", "Ey", "Ez"):
            combined = 2.3 * basis_a[name][index] - 0.7 * basis_b[name][index]
            row[f"direct_{name}"] = direct[name][index]
            row[f"combined_{name}"] = combined
            row[f"delta_{name}"] = direct[name][index] - combined
        rows.append(row)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=tuple(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_resource_report(output: Path, roots: list[Path]) -> None:
    keys = (
        "fem_vertex_dofs", "fem_edge_dofs", "fem_total_dofs",
        "fem_matrix_nonzeros", "assembly_seconds", "solver_iterations",
        "solve_seconds", "field_sampling_seconds", "peak_rss_mib",
        "estimated_matrix_storage_bytes",
    )
    rows = []
    seen: set[str] = set()
    for root in roots:
        for path in root.rglob("*.h5"):
            with h5py.File(path, "r") as handle:
                if int(handle.attrs.get("fem_element_order", 0)) != 2:
                    continue
                digest = sha256(path)
                if digest in seen:
                    continue
                seen.add(digest)
                row = {"artifact": str(path.relative_to(ROOT)), "sha256": digest}
                row.update({key: handle.attrs.get(key, "") for key in keys})
                rows.append(row)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=("artifact", "sha256", *keys))
        writer.writeheader()
        writer.writerows(rows)


def ez_statistics(field: Path, reference_ez: np.ndarray | None) -> dict[str, Any]:
    with h5py.File(field, "r") as handle:
        mask = np.asarray(handle["valid_mask"], dtype=bool)
        ez = np.asarray(handle["Ez"], dtype=float)[mask]
        magnitude = np.sqrt(sum(
            np.asarray(handle[name], dtype=float)[mask] ** 2
            for name in ("Ex", "Ey", "Ez")))
    row: dict[str, Any] = {
        "field": str(field.relative_to(ROOT)),
        "Ez_max_abs_V_per_m": float(np.max(np.abs(ez))),
        "Ez_rms_V_per_m": float(np.sqrt(np.mean(ez * ez))),
        "Ez_p95_abs_V_per_m": float(np.percentile(np.abs(ez), 95.0)),
        "Ez_normalized_by_characteristic_field": float(
            np.max(np.abs(ez)) / max(float(np.max(magnitude)), 1e-30)),
    }
    if reference_ez is not None:
        row.update({
            "independent_Ez_max_abs_V_per_m": float(np.max(np.abs(reference_ez))),
            "independent_Ez_rms_V_per_m": float(np.sqrt(np.mean(reference_ez ** 2))),
            "independent_Ez_p95_abs_V_per_m": float(
                np.percentile(np.abs(reference_ez), 95.0)),
        })
    return row


def interior_tet_parity_grids(
    mesh: Any,
    count: int = 12,
    margin: float = EZ_PARITY_BARYCENTRIC_MARGIN,
) -> list[dict[str, Any]]:
    """Build small Cartesian grids strictly inside deterministic original tets."""
    if not 0.0 < margin < 0.25:
        raise ValueError("barycentric margin must be between zero and 0.25")
    indices = np.unique(np.linspace(
        0, mesh.tets.shape[0] - 1, min(count, mesh.tets.shape[0]),
        dtype=np.int64,
    ))
    grids: list[dict[str, Any]] = []
    for tet_index in indices:
        vertices = mesh.nodes[mesh.tets[tet_index]]
        center = np.mean(vertices, axis=0)
        transform = (vertices[1:] - vertices[0]).T
        tail_gradients = np.linalg.inv(transform)
        gradients = np.vstack(
            [-np.sum(tail_gradients, axis=0), tail_gradients])
        max_l1_gradient = float(np.max(np.sum(np.abs(gradients), axis=1)))
        half_width = 0.5 * (0.25 - margin) / max(max_l1_gradient, 1e-30)
        axes = tuple(np.asarray(
            [center[axis] - half_width, center[axis] + half_width],
            dtype=float,
        ) for axis in range(3))
        points = np.stack(
            np.meshgrid(*axes, indexing="ij"), axis=-1).reshape((-1, 3))
        tet_indices = np.full(points.shape[0], int(tet_index), dtype=np.int64)
        barycentric, _ = barycentric_coordinates(
            points, mesh.nodes, mesh.tets, tet_indices)
        minimum = float(np.min(barycentric))
        if minimum < margin:
            raise RuntimeError(
                f"interior parity grid margin {minimum:.6g} is below {margin:.6g}")
        grids.append({
            "tetrahedron_index": int(tet_index),
            "axes": axes,
            "points": points,
            "minimum_barycentric_coordinate": minimum,
        })
    return grids


def run_direct_p2_parity_cloud(
    output_dir: Path,
    fieldsolver: Path,
    case: str,
    level: str,
    mesh: Any,
    boundaries: list[dict[str, Any]],
    solution: Any,
) -> tuple[dict[str, Any], list[dict[str, Any]], list[Path]]:
    grids = interior_tet_parity_grids(mesh)
    case_dir = (
        output_dir / "ez_direct_parity"
        / case.replace(".", "_").replace("+", "pos").replace("-", "neg")
        / level
    )
    outputs: list[dict[str, Any]] = []
    field_paths: list[Path] = []
    for index, grid in enumerate(grids):
        field_path = case_dir / f"tet_{grid['tetrahedron_index']}.h5"
        field_paths.append(field_path)
        outputs.append({
            "id": f"tet_{index}",
            "kind": "cartesian_field_array",
            "path": str(field_path),
            "grid": {
                f"{axis}_m": grid["axes"][axis_index].tolist()
                for axis_index, axis in enumerate(("x", "y", "z"))
            },
        })
    config = {
        "fieldsolver": {
            "backend": "fem_tet",
            "element_order": 2,
            "geometry": {
                "source": "inline",
                "type": "imported_mesh",
                "mesh_file": str(mesh.path),
                "electrodes": [
                    {"id": "inner", "physical_group": "inner_conductor_surface"},
                    {"id": "outer", "physical_group": "outer_conductor_surface"},
                    {"id": "z_min_face", "physical_group": "z_min_neumann_surface"},
                    {"id": "z_max_face", "physical_group": "z_max_neumann_surface"},
                ],
            },
            "boundaries": boundaries,
            "numerics": {
                "tolerance": 1e-12,
                "max_iterations": 50000,
                "preconditioner": "jacobi",
            },
            "outputs": outputs,
        }
    }
    case_dir.mkdir(parents=True, exist_ok=True)
    config_path = case_dir / "config.json"
    config_path.write_text(
        json.dumps(config, indent=2) + "\n", encoding="utf-8")
    for path in field_paths:
        path.unlink(missing_ok=True)
    process = run_command(
        [str(fieldsolver), "--config", str(config_path)],
        cwd=case_dir,
        stdout=case_dir / "stdout.log",
        stderr=case_dir / "stderr.log",
        timeout_s=180.0,
        env={
            **os.environ,
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
        },
    )
    if (
        process.timed_out
        or process.returncode != 0
        or any(not path.exists() for path in field_paths)
    ):
        raise RuntimeError(f"{case} {level}: direct P2 parity cloud failed")

    cpp_parts: dict[str, list[np.ndarray]] = {
        name: [] for name in ("phi", "Ex", "Ey", "Ez")}
    point_parts: list[np.ndarray] = []
    intended_indices: list[np.ndarray] = []
    margins: list[float] = []
    for grid, path in zip(grids, field_paths):
        points, values = field_grid(path)
        if not np.allclose(points, grid["points"], rtol=0.0, atol=1e-15):
            raise RuntimeError(f"{path}: direct parity grid changed in output")
        point_parts.append(points)
        for name in cpp_parts:
            cpp_parts[name].append(values[name])
        intended_indices.append(np.full(
            points.shape[0], grid["tetrahedron_index"], dtype=np.int64))
        margins.append(float(grid["minimum_barycentric_coordinate"]))

    points = np.vstack(point_parts)
    cpp = {name: np.concatenate(parts) for name, parts in cpp_parts.items()}
    intended = np.concatenate(intended_indices)
    reference_phi, reference_e, found_indices = evaluate_solution(solution, points)
    metrics = parity_metrics(cpp, reference_phi, reference_e)
    metrics.update({
        "point_count": float(points.shape[0]),
        "minimum_barycentric_coordinate": min(margins),
        "tetrahedron_association_mismatch_count": float(
            np.count_nonzero(found_indices != intended)),
    })
    rows = []
    for index, point in enumerate(points):
        rows.append({
            "case": case,
            "mesh_level": level,
            "point_index": index,
            "x_m": point[0],
            "y_m": point[1],
            "z_m": point[2],
            "minimum_required_barycentric_coordinate": EZ_PARITY_BARYCENTRIC_MARGIN,
            "intended_original_tetrahedron_index": int(intended[index]),
            "independent_original_tetrahedron_index": int(found_indices[index]),
            "phi_cpp": cpp["phi"][index],
            "phi_independent": reference_phi[index],
            "Ex_cpp": cpp["Ex"][index],
            "Ex_independent": reference_e[index, 0],
            "Ey_cpp": cpp["Ey"][index],
            "Ey_independent": reference_e[index, 1],
            "Ez_cpp": cpp["Ez"][index],
            "Ez_independent": reference_e[index, 2],
        })
    parity_passed = (
        parity_status(metrics) == "PASS"
        and metrics["minimum_barycentric_coordinate"]
        >= EZ_PARITY_BARYCENTRIC_MARGIN
        and metrics["tetrahedron_association_mismatch_count"] == 0.0
    )
    result = result_row(
        f"P2-B.functional.Ez_direct_parity.{case}.{level}",
        "PASS" if parity_passed else "FAIL",
        metrics,
        {
            "phi_relative_error": 1e-9,
            "E_relative_error": 1e-8,
            "minimum_barycentric_coordinate": EZ_PARITY_BARYCENTRIC_MARGIN,
            "tetrahedron_association_mismatch_count": 0.0,
        },
        reason=(
            "direct C++ P2 versus independent scikit-fem P2 on unambiguous "
            "original-tetrahedron interior points"
        ),
        artifacts={
            "mesh": str(mesh.path.relative_to(ROOT)),
            "config": str(config_path.relative_to(ROOT)),
        },
    )
    return result, rows, [config_path, *field_paths]


def write_ez_review(
    output_dir: Path,
    campaign_root: Path,
    fieldsolver: Path,
) -> tuple[list[dict[str, Any]], list[Path]]:
    rows: list[dict[str, Any]] = []
    direct_rows: list[dict[str, Any]] = []
    artifacts: list[Path] = []
    result_rows: list[dict[str, Any]] = []

    def grouped_range(values: np.ndarray, points: np.ndarray) -> float:
        radii = np.round(np.linalg.norm(points[:, :2], axis=1), 12)
        z_values = np.round(points[:, 2], 12)
        maximum = 0.0
        for radius in np.unique(radii):
            for z_value in np.unique(z_values):
                selected = (radii == radius) & (z_values == z_value)
                if np.count_nonzero(selected) > 1:
                    maximum = max(maximum, float(np.ptp(values[selected])))
        return maximum

    definitions = (
        {
            "case": "PV-04",
            "point_cloud": campaign_root / "PV-04/annular_release_point_cloud.json",
            "mesh_1p00mm": campaign_root / "PV-04/mesh/annular_compare.msh",
            "field_1p00mm": campaign_root / "PV-04/field/tet_fem.h5",
            "boundaries": [
                {"target": "inner", "type": "dirichlet", "potential_V": 1.0},
                {"target": "outer", "type": "dirichlet", "potential_V": 0.0},
                {"target": "z_min_face", "type": "neumann",
                 "normal_dphi_dn_V_per_m": 0.0},
                {"target": "z_max_face", "type": "neumann",
                 "normal_dphi_dn_V_per_m": 0.0},
            ],
            "reference": lambda mesh: solve_dirichlet_laplace(
                mesh, 2, {
                    "inner_conductor_surface": 1.0,
                    "outer_conductor_surface": 0.0,
                }),
        },
        *(
            {
                "case": f"PV-06.{sign}",
                "point_cloud": campaign_root / "PV-06/annular_release_point_cloud.json",
                "mesh_1p00mm": campaign_root / "PV-06/mesh/floating_annular.msh",
                "field_1p00mm": (
                    campaign_root / "PV-06/field"
                    / f"PV-06.floating_q_tet_fem.q_{suffix}.h5"
                ),
                "boundaries": [
                    {"target": "inner", "type": "floating_potential",
                     "constraint": {"kind": "net_charge_C", "value": charge}},
                    {"target": "outer", "type": "dirichlet", "potential_V": 0.0},
                    {"target": "z_min_face", "type": "neumann",
                     "normal_dphi_dn_V_per_m": 0.0},
                    {"target": "z_max_face", "type": "neumann",
                     "normal_dphi_dn_V_per_m": 0.0},
                ],
                "reference": (
                    lambda mesh, charge=charge: solve_electrostatic(
                        mesh,
                        2,
                        {"outer_conductor_surface": 0.0},
                        floating_charges_C={
                            "inner_conductor_surface": charge},
                    )
                ),
            }
            for sign, suffix, charge in (
                ("+Q", "pos", EPSILON_0_F_PER_M * 0.75),
                ("-Q", "neg", -EPSILON_0_F_PER_M * 0.75),
            )
        ),
    )
    coarse_mesh = campaign_root / "PV-08/mesh/annular_mesh_1p50mm.msh"
    positive_floating_references: dict[str, Any] = {}
    electrodes = [
        {"id": "inner", "physical_group": "inner_conductor_surface"},
        {"id": "outer", "physical_group": "outer_conductor_surface"},
        {"id": "z_min_face", "physical_group": "z_min_neumann_surface"},
        {"id": "z_max_face", "physical_group": "z_max_neumann_surface"},
    ]
    for definition in definitions:
        points = np.asarray(json.loads(
            Path(definition["point_cloud"]).read_text(
                encoding="utf-8"))["points"], dtype=float)
        case_rows = []
        for level in ("1p50mm", "1p00mm"):
            mesh_path = (
                coarse_mesh if level == "1p50mm"
                else Path(definition["mesh_1p00mm"])
            )
            if level == "1p00mm":
                field_path = Path(definition["field_1p00mm"])
            else:
                case_dir = (
                    output_dir / "ez_review"
                    / str(definition["case"]).replace(".", "_").replace("+", "pos").replace("-", "neg")
                    / level
                )
                field_path = case_dir / "field.h5"
                config = {
                    "fieldsolver": {
                        "backend": "fem_tet",
                        "element_order": 2,
                        "geometry": {
                            "source": "inline",
                            "type": "imported_mesh",
                            "mesh_file": str(mesh_path),
                            "electrodes": electrodes,
                        },
                        "boundaries": definition["boundaries"],
                        "numerics": {
                            "tolerance": 1e-10,
                            "max_iterations": 30000,
                            "preconditioner": "jacobi",
                        },
                        "outputs": [{
                            "id": "ez_review",
                            "kind": "cartesian_field_array",
                            "path": str(field_path),
                            "grid": {
                                axis: sorted(set(
                                    points[:, index].astype(float).tolist()))
                                for index, axis in enumerate(
                                    ("x_m", "y_m", "z_m"))
                            },
                        }],
                    }
                }
                run_cpp_config(fieldsolver, case_dir, config, field_path)

            cpp = checked_trilinear_sample(field_path, points)
            mesh = load_gmsh_tet_mesh(mesh_path)
            if definition["case"] == "PV-06.-Q":
                positive = positive_floating_references[level]
                solution = replace(
                    positive,
                    values=-positive.values,
                    metadata={
                        **positive.metadata,
                        "derived_by_exact_linearity_from": "PV-06.+Q",
                        "charge_sign": -1,
                    },
                )
            else:
                solution = definition["reference"](mesh)
                if definition["case"] == "PV-06.+Q":
                    positive_floating_references[level] = solution
            _, _, physical_tet_indices = evaluate_solution(solution, points)
            physical_barycentric, _ = barycentric_coordinates(
                points, mesh.nodes, mesh.tets, physical_tet_indices)
            minimum_physical_barycentric = np.min(
                physical_barycentric, axis=1)
            face_point_count = int(np.count_nonzero(
                minimum_physical_barycentric
                <= EZ_FACE_BARYCENTRIC_TOLERANCE))
            cpp_e = np.column_stack(
                [cpp[name] for name in ("Ex", "Ey", "Ez")])
            cpp_ez = cpp_e[:, 2]
            with h5py.File(field_path, "r") as handle:
                production_solver_tolerance = float(
                    handle.attrs["solver_tolerance"])
                production_solver_relative_residual = float(
                    handle.attrs["solver_relative_residual"])
            characteristic = max(
                float(np.max(np.linalg.norm(cpp_e, axis=1))), 1e-30)
            absolute_range = grouped_range(cpp_ez, points)
            row = {
                "case": definition["case"],
                "mesh_level": level,
                "point_count": points.shape[0],
                "tetrahedral_face_point_count": face_point_count,
                "strictly_interior_point_count": (
                    points.shape[0] - face_point_count),
                "face_barycentric_tolerance": EZ_FACE_BARYCENTRIC_TOLERANCE,
                "minimum_barycentric_coordinate": float(
                    np.min(minimum_physical_barycentric)),
                "production_solver_tolerance": production_solver_tolerance,
                "production_solver_relative_residual": (
                    production_solver_relative_residual),
                "E_characteristic_V_per_m": characteristic,
                "Ez_absolute_max_V_per_m": float(np.max(np.abs(cpp_ez))),
                "Ez_azimuthal_abs_range_V_per_m": absolute_range,
                "Ez_rms_V_per_m": float(np.sqrt(np.mean(cpp_ez ** 2))),
                "Ez_p95_abs_V_per_m": float(
                    np.percentile(np.abs(cpp_ez), 95.0)),
                "Ez_azimuthal_rel_range": absolute_range / characteristic,
            }
            rows.append(row)
            case_rows.append(row)
            result_rows.append(result_row(
                f"P2-B.accuracy.Ez_review.{definition['case']}.{level}",
                "DIAG",
                {key: float(value) for key, value in row.items()
                 if key not in ("case", "mesh_level")},
                reason=(
                    "official physical-validation cloud production metrics; "
                    "tetrahedral-face membership is diagnostic and is not used "
                    "for direct pointwise parity"
                ),
                artifacts={
                    "mesh": str(mesh_path.relative_to(ROOT)),
                    "field_array": str(field_path.relative_to(ROOT)),
                    "point_cloud": str(
                        Path(definition["point_cloud"]).relative_to(ROOT)),
                },
            ))
            artifacts.extend(
                [field_path, mesh_path, Path(definition["point_cloud"])])
            direct_result, point_rows, direct_artifacts = (
                run_direct_p2_parity_cloud(
                    output_dir,
                    fieldsolver,
                    str(definition["case"]),
                    level,
                    mesh,
                    definition["boundaries"],
                    solution,
                )
            )
            result_rows.append(direct_result)
            direct_rows.extend(point_rows)
            artifacts.extend(direct_artifacts)
        result_rows.append(result_row(
            f"P2-B.accuracy.Ez_review.{definition['case']}.convergence",
            "DIAG",
            {
                "Ez_abs_range_coarse_to_fine_ratio": (
                    case_rows[1]["Ez_azimuthal_abs_range_V_per_m"]
                    / max(case_rows[0]["Ez_azimuthal_abs_range_V_per_m"], 1e-30)
                ),
                "Ez_rms_coarse_to_fine_ratio": (
                    case_rows[1]["Ez_rms_V_per_m"]
                    / max(case_rows[0]["Ez_rms_V_per_m"], 1e-30)
                ),
            },
            reason="mesh-level convergence diagnostic on identical points",
        ))
    output = output_dir / "p2_b_ez_metric_review.csv"
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=tuple(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    direct_output = output_dir / "p2_b_ez_direct_parity.csv"
    with direct_output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=tuple(direct_rows[0]))
        writer.writeheader()
        writer.writerows(direct_rows)
    report = output_dir / "p2_b_ez_metric_review.md"
    report.write_text(
        "\n".join([
            "# P2 Ez Metric Review",
            "",
            "The approved mandatory threshold is:",
            "",
            "`Ez_azimuthal_rel_range <= 0.01`",
            "",
            "The reviewed relative metric is:",
            "",
            "`Ez_azimuthal_rel_range = Ez_azimuthal_abs_range / max(||E||)`",
            "",
            "This is the same characteristic-field denominator used by the "
            "existing tangential relative metrics. The physical-metric table uses "
            "the exact committed PV-04 and PV-06 point clouds. Points on original "
            "tetrahedral faces are explicitly counted and are not used to claim "
            "direct field parity because the P2 gradient is element-local.",
            "",
            "## Direct P2 parity",
            "",
            "Direct C++ P2 versus independent scikit-fem P2 parity is evaluated "
            "separately on deterministic points with minimum barycentric "
            f"coordinate >= {EZ_PARITY_BARYCENTRIC_MARGIN:.2f} in their original "
            "tetrahedra.",
            "",
            "The previous 1.00-mm discrepancy came from treating the official "
            "physical-validation artifact, solved with the release-default CG "
            "tolerance of 1e-6, as a direct solver-parity artifact. The small "
            "near-zero axial component exposes the remaining iterative residual. "
            "The dedicated parity solve uses tolerance 1e-12 and the existing "
            "independent parity limits. Exact tetrahedral-face membership is "
            "reported separately and was zero on these official point clouds.",
            "",
            "The absolute range, RMS and p95 remain mandatory finite diagnostics.",
            "",
        ]) + "\n",
        encoding="utf-8",
    )
    artifacts.extend([output, direct_output, report])
    return result_rows, artifacts


def write_reference_cube(path: Path) -> None:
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
    counts: dict[tuple[int, int, int], int] = {}
    for tet in tets:
        for face in (
            (tet[0], tet[1], tet[2]), (tet[0], tet[1], tet[3]),
            (tet[0], tet[2], tet[3]), (tet[1], tet[2], tet[3]),
        ):
            key = tuple(sorted(int(node) for node in face))
            counts[key] = counts.get(key, 0) + 1
    triangles = np.asarray([face for face, count in counts.items() if count == 1])
    tags = np.asarray([
        1 if np.allclose(points[face, 2], 0.0)
        else 2 if np.allclose(points[face, 2], 1.0)
        else 3
        for face in triangles
    ])
    meshio.write(
        path,
        meshio.Mesh(
            points,
            [("triangle", triangles), ("tetra", tets)],
            cell_data={
                "gmsh:physical": [tags, np.full(tets.shape[0], 4)],
                "gmsh:geometrical": [tags, np.full(tets.shape[0], 4)],
            },
            field_data={
                "bottom": np.asarray([1, 2]), "top": np.asarray([2, 2]),
                "sides": np.asarray([3, 2]), "volume": np.asarray([4, 3]),
            },
        ),
        file_format="gmsh22",
        binary=False,
    )


def cube_config(
    mesh: Path,
    output: Path,
    boundaries: list[dict[str, Any]],
    *,
    element_order: int | None = 2,
) -> dict[str, Any]:
    fieldsolver: dict[str, Any] = {
        "backend": "fem_tet",
        "geometry": {
            "source": "inline",
            "type": "imported_mesh",
            "mesh_file": str(mesh),
            "electrodes": [
                {"id": name, "physical_group": name}
                for name in ("bottom", "top", "sides")
            ],
        },
        "boundaries": boundaries,
        "numerics": {
            "tolerance": 1e-12,
            "max_iterations": 50000,
            "preconditioner": "jacobi",
        },
        "outputs": [{
            "id": "parity",
            "kind": "cartesian_field_array",
            "path": str(output),
            "grid": {
                "x_m": [0.17, 0.71],
                "y_m": [0.19, 0.23],
                "z_m": [0.31, 0.83],
            },
        }],
    }
    if element_order is not None:
        fieldsolver["element_order"] = element_order
    return {"fieldsolver": fieldsolver}


def run_cpp_config(
    executable: Path,
    case_dir: Path,
    config: dict[str, Any],
    output: Path,
) -> tuple[np.ndarray, dict[str, np.ndarray], dict[str, Any]]:
    case_dir.mkdir(parents=True, exist_ok=True)
    config_path = case_dir / "config.json"
    config_path.write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
    output.unlink(missing_ok=True)
    process = run_command(
        [str(executable), "--config", str(config_path)],
        cwd=case_dir,
        stdout=case_dir / "stdout.log",
        stderr=case_dir / "stderr.log",
        timeout_s=120.0,
        env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
             "MKL_NUM_THREADS": "1"},
    )
    if process.timed_out or process.returncode != 0 or not output.exists():
        raise RuntimeError(f"production P2 cube case failed: {case_dir.name}")
    points, values = field_grid(output)
    with h5py.File(output, "r") as handle:
        metadata = {key: handle.attrs[key].item()
                    if isinstance(handle.attrs[key], np.generic)
                    else handle.attrs[key] for key in handle.attrs}
    return points, values, metadata


def parity_metrics(
    cpp: dict[str, np.ndarray],
    reference_phi: np.ndarray,
    reference_e: np.ndarray,
) -> dict[str, float]:
    cpp_e = np.column_stack([cpp[name] for name in ("Ex", "Ey", "Ez")])
    return {
        "phi_relative_error": float(
            np.linalg.norm(cpp["phi"] - reference_phi)
            / max(float(np.linalg.norm(reference_phi)), 1e-30)),
        "E_relative_error": float(
            np.linalg.norm(cpp_e - reference_e)
            / max(float(np.linalg.norm(reference_e)), 1e-30)),
    }


def parity_status(metrics: dict[str, float], *, floating: bool = False) -> str:
    passed = (
        math.isfinite(metrics["phi_relative_error"])
        and metrics["phi_relative_error"] <= 1e-9
        and math.isfinite(metrics["E_relative_error"])
        and metrics["E_relative_error"] <= 1e-8
    )
    if floating:
        passed = passed and metrics["floating_voltage_difference_V"] <= 1e-9
    return "PASS" if passed else "FAIL"


def write_independent_reference(
    output: Path,
    fieldsolver: Path,
) -> tuple[list[dict[str, Any]], list[Path]]:
    mesh_path = output / "p2_b_independent_cube.msh"
    write_reference_cube(mesh_path)
    mesh = load_gmsh_tet_mesh(mesh_path)
    rows: list[dict[str, Any]] = []
    artifacts = [mesh_path]
    point_rows: list[dict[str, Any]] = []
    definitions: dict[str, dict[str, Any]] = {
        "neumann": {
            "boundaries": [
                {"target": "bottom", "type": "dirichlet", "potential_V": 0.0},
                {"target": "top", "type": "neumann",
                 "normal_dphi_dn_V_per_m": 2.5},
                {"target": "sides", "type": "neumann",
                 "normal_dphi_dn_V_per_m": 0.0},
            ],
            "reference": lambda: solve_electrostatic(
                mesh, 2, {"bottom": 0.0}, neumann_values={"top": 2.5}),
            "case": "P2-B.functional.independent_neumann_parity",
        },
        "floating_zero": {
            "boundaries": [
                {"target": "bottom", "type": "dirichlet", "potential_V": 0.0},
                {"target": "top", "type": "floating_potential",
                 "constraint": {"kind": "net_charge_C", "value": 0.0}},
                {"target": "sides", "type": "neumann",
                 "normal_dphi_dn_V_per_m": 0.0},
            ],
            "reference": lambda: solve_electrostatic(
                mesh, 2, {"bottom": 0.0}, floating_charges_C={"top": 0.0}),
            "case": "P2-B.functional.independent_floating_zero_parity",
            "voltage": 0.0,
        },
        "floating_positive": {
            "boundaries": [
                {"target": "bottom", "type": "dirichlet", "potential_V": 0.0},
                {"target": "top", "type": "floating_potential",
                 "constraint": {"kind": "net_charge_C",
                                "value": EPSILON_0_F_PER_M * 0.75}},
                {"target": "sides", "type": "neumann",
                 "normal_dphi_dn_V_per_m": 0.0},
            ],
            "reference": lambda: solve_electrostatic(
                mesh, 2, {"bottom": 0.0},
                floating_charges_C={"top": EPSILON_0_F_PER_M * 0.75}),
            "case": "P2-B.functional.independent_floating_positive_parity",
            "voltage": 0.75,
        },
        "floating_negative": {
            "boundaries": [
                {"target": "bottom", "type": "dirichlet", "potential_V": 0.0},
                {"target": "top", "type": "floating_potential",
                 "constraint": {"kind": "net_charge_C",
                                "value": -EPSILON_0_F_PER_M * 0.75}},
                {"target": "sides", "type": "neumann",
                 "normal_dphi_dn_V_per_m": 0.0},
            ],
            "reference": lambda: solve_electrostatic(
                mesh, 2, {"bottom": 0.0},
                floating_charges_C={"top": -EPSILON_0_F_PER_M * 0.75}),
            "case": "P2-B.functional.independent_floating_negative_parity",
            "voltage": -0.75,
        },
        "direct_combined": {
            "boundaries": [
                {"target": "bottom", "type": "dirichlet", "potential_V": 2.3},
                {"target": "top", "type": "dirichlet", "potential_V": -0.7},
                {"target": "sides", "type": "neumann",
                 "normal_dphi_dn_V_per_m": 0.0},
            ],
            "reference": lambda: solve_dirichlet_laplace(
                mesh, 2, {"bottom": 2.3, "top": -0.7}),
            "case": "P2-B.functional.independent_direct_combined_parity",
        },
    }
    cpp_values: dict[str, dict[str, np.ndarray]] = {}
    points: np.ndarray | None = None
    reference_metadata: dict[str, Any] = {}
    for label, definition in definitions.items():
        case_dir = output / "same_mesh_parity" / label
        field_path = case_dir / "field.h5"
        points, cpp, cpp_metadata = run_cpp_config(
            fieldsolver,
            case_dir,
            cube_config(mesh_path, field_path, definition["boundaries"]),
            field_path,
        )
        artifacts.append(field_path)
        cpp_values[label] = cpp
        solution = definition["reference"]()
        reference_phi, reference_e, tet_indices = evaluate_solution(solution, points)
        metrics = parity_metrics(cpp, reference_phi, reference_e)
        if "voltage" in definition:
            voltage = float(definition["voltage"])
            observed = float(np.mean(np.divide(
                cpp["phi"], points[:, 2],
                out=np.zeros_like(cpp["phi"]), where=points[:, 2] != 0.0)))
            metrics["floating_voltage_difference_V"] = abs(observed - voltage)
        rows.append(result_row(
            definition["case"],
            parity_status(metrics, floating="voltage" in definition),
            metrics,
            {
                "phi_relative_error": 1e-9,
                "E_relative_error": 1e-8,
                **({"floating_voltage_difference_V": 1e-9}
                   if "voltage" in definition else {}),
            },
            artifacts={"field_array": str(field_path.relative_to(ROOT))},
        ))
        reference_metadata[label] = {
            "independent": solution.metadata,
            "cpp": cpp_metadata,
        }
        for index, point in enumerate(points):
            point_rows.append({
                "case": label,
                "point_index": index,
                "x_m": point[0], "y_m": point[1], "z_m": point[2],
                "phi_cpp": cpp["phi"][index],
                "phi_reference": reference_phi[index],
                "Ex_cpp": cpp["Ex"][index],
                "Ey_cpp": cpp["Ey"][index],
                "Ez_cpp": cpp["Ez"][index],
                "Ex_reference": reference_e[index, 0],
                "Ey_reference": reference_e[index, 1],
                "Ez_reference": reference_e[index, 2],
                "original_tetrahedron_index": int(tet_indices[index]),
            })

    assert points is not None
    basis_definitions = {
        "basis_A": (1.0, 0.0),
        "basis_B": (0.0, 1.0),
    }
    for label, (bottom, top) in basis_definitions.items():
        case_dir = output / "same_mesh_parity" / label
        field_path = case_dir / "field.h5"
        _, cpp, _ = run_cpp_config(
            fieldsolver,
            case_dir,
            cube_config(mesh_path, field_path, [
                {"target": "bottom", "type": "dirichlet", "potential_V": bottom},
                {"target": "top", "type": "dirichlet", "potential_V": top},
                {"target": "sides", "type": "neumann",
                 "normal_dphi_dn_V_per_m": 0.0},
            ]),
            field_path,
        )
        cpp_values[label] = cpp
        artifacts.append(field_path)
    direct_cpp = cpp_values["direct_combined"]
    superposition_metrics: dict[str, float] = {}
    for name in ("phi", "Ex", "Ey", "Ez"):
        combined = 2.3 * cpp_values["basis_A"][name] - 0.7 * cpp_values["basis_B"][name]
        superposition_metrics[f"{name}_max_abs_error"] = float(
            np.max(np.abs(direct_cpp[name] - combined)))
    rows.append(result_row(
        "P2-B.functional.independent_superposition_parity",
        "PASS" if max(superposition_metrics.values()) <= 1e-9 else "FAIL",
        superposition_metrics,
        {key: 1e-9 for key in superposition_metrics},
    ))

    p1_outputs = []
    for label, order in (("p1_omitted", None), ("p1_explicit", 1)):
        case_dir = output / "same_mesh_parity" / label
        field_path = case_dir / "field.h5"
        _, values, _ = run_cpp_config(
            fieldsolver,
            case_dir,
            cube_config(
                mesh_path,
                field_path,
                definitions["direct_combined"]["boundaries"],
                element_order=order,
            ),
            field_path,
        )
        p1_outputs.append(values)
        artifacts.append(field_path)
    p1_delta = max(
        float(np.max(np.abs(p1_outputs[0][name] - p1_outputs[1][name])))
        for name in ("phi", "Ex", "Ey", "Ez")
    )
    rows.append(result_row(
        "P2-B.functional.p1_regression",
        "PASS" if p1_delta == 0.0 else "FAIL",
        {"omitted_vs_explicit_max_abs": p1_delta},
        {"omitted_vs_explicit_max_abs": 0.0},
    ))

    per_point_path = output / "p2_b_cpp_vs_independent_per_point.csv"
    with per_point_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=tuple(point_rows[0]))
        writer.writeheader()
        writer.writerows(point_rows)
    metadata_path = output / "p2_b_independent_reference.json"
    metadata_path.write_text(
        json.dumps(reference_metadata, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    artifacts.extend([per_point_path, metadata_path])
    return rows, artifacts


def load_fieldarray_sampler(path: Path):
    with h5py.File(path, "r") as handle:
        axes = tuple(np.asarray(handle[name], dtype=float) for name in ("x", "y", "z"))
        values = {
            name: np.asarray(handle[name], dtype=float)
            for name in ("phi", "Ex", "Ey", "Ez")
        }
        valid = np.asarray(handle["valid_mask"], dtype=np.uint8)

    def sample(points: np.ndarray) -> dict[str, np.ndarray]:
        points = np.asarray(points, dtype=float)
        if points.ndim != 2 or points.shape[1] != 3 or not np.all(np.isfinite(points)):
            raise ValueError("FieldArray sample points must be finite with shape (N, 3)")
        lower = []
        weights = []
        for dimension, axis in enumerate(axes):
            coordinates = points[:, dimension]
            if np.any(coordinates < axis[0]) or np.any(coordinates > axis[-1]):
                raise ValueError("trajectory stage point is outside the FieldArray")
            index = np.searchsorted(axis, coordinates, side="right") - 1
            index = np.clip(index, 0, axis.size - 2)
            lower.append(index)
            weights.append(
                (coordinates - axis[index]) / (axis[index + 1] - axis[index]))
        result = {name: np.zeros(points.shape[0], dtype=float) for name in values}
        for dx in (0, 1):
            wx = (1.0 - weights[0]) if dx == 0 else weights[0]
            for dy in (0, 1):
                wy = (1.0 - weights[1]) if dy == 0 else weights[1]
                for dz in (0, 1):
                    wz = (1.0 - weights[2]) if dz == 0 else weights[2]
                    index = (
                        lower[0] + dx, lower[1] + dy, lower[2] + dz)
                    if np.any(valid[index] != 1):
                        raise ValueError("trajectory stage point uses an invalid FieldArray cell")
                    weight = wx * wy * wz
                    for name, field in values.items():
                        result[name] += weight * field[index]
        if any(not np.all(np.isfinite(field)) for field in result.values()):
            raise ValueError("FieldArray trajectory sampling produced non-finite values")
        return result

    return sample


def integrate_python_rk4(
    positions0: np.ndarray,
    velocities0: np.ndarray,
    dt_s: float,
    steps: int,
    acceleration_scale: float,
    electric_field,
    *,
    sample_times_s: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Integrate at nominal steps or validated accepted endpoints from t=0.

    The horizon is always steps * dt_s, regardless of the number of saved
    endpoints. A terminal roundoff remainder is integrated, never discarded.
    """
    if sample_times_s is None:
        step_sizes = np.full(steps, dt_s)
    else:
        times = np.asarray(sample_times_s, dtype=float)
        horizon = dt_s * steps
        tolerance = 64 * np.finfo(float).eps * horizon
        if (times.ndim != 1 or times.size == 0
                or not np.all(np.isfinite(times))
                or times[0] <= 0 or np.any(np.diff(times) <= 0)
                or abs(times[-1] - horizon) > tolerance):
            raise ValueError("RK4 sample times must increase from zero to the requested horizon")
        step_sizes = np.diff(np.concatenate(([0.0], times)))
        if np.any(step_sizes > dt_s + tolerance):
            raise ValueError("RK4 sample times omit a nominal integration endpoint")
    positions = positions0.copy()
    velocities = velocities0.copy()
    position_history = [positions.copy()]
    velocity_history = [velocities.copy()]
    stage_points = []

    def derivative(
        stage_positions: np.ndarray,
        stage_velocities: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        stage_points.append(stage_positions.copy())
        return stage_velocities, acceleration_scale * electric_field(stage_positions)

    for dt_s in step_sizes:
        k1x, k1v = derivative(positions, velocities)
        k2x, k2v = derivative(
            positions + 0.5 * dt_s * k1x,
            velocities + 0.5 * dt_s * k1v)
        k3x, k3v = derivative(
            positions + 0.5 * dt_s * k2x,
            velocities + 0.5 * dt_s * k2v)
        k4x, k4v = derivative(
            positions + dt_s * k3x, velocities + dt_s * k3v)
        positions += dt_s * (k1x + 2.0 * k2x + 2.0 * k3x + k4x) / 6.0
        velocities += dt_s * (k1v + 2.0 * k2v + 2.0 * k3v + k4v) / 6.0
        position_history.append(positions.copy())
        velocity_history.append(velocities.copy())
    return (
        np.asarray(position_history),
        np.asarray(velocity_history),
        np.concatenate(stage_points),
    )


def trajectory_comparison(
    reference_positions: np.ndarray,
    reference_velocities: np.ndarray,
    observed_positions: np.ndarray,
    observed_velocities: np.ndarray,
    displacement_scale: float,
    speed_scale: float,
    prefix: str,
) -> dict[str, float]:
    position_delta = np.linalg.norm(
        observed_positions - reference_positions, axis=-1)
    velocity_delta = np.linalg.norm(
        observed_velocities - reference_velocities, axis=-1)
    return {
        f"{prefix}_position_max_m": float(np.max(position_delta)),
        f"{prefix}_position_rms_m": float(np.sqrt(np.mean(position_delta ** 2))),
        f"{prefix}_velocity_max_m_per_s": float(np.max(velocity_delta)),
        f"{prefix}_velocity_rms_m_per_s": float(
            np.sqrt(np.mean(velocity_delta ** 2))),
        f"{prefix}_normalized_position_max": float(
            np.max(position_delta) / displacement_scale),
        f"{prefix}_normalized_velocity_max": float(
            np.max(velocity_delta) / speed_scale),
    }


def write_quadrupole_trajectory(
    output: Path,
    campaign_root: Path,
    fieldsolver: Path,
    icarion_main: Path,
) -> tuple[list[dict[str, Any]], list[Path]]:
    case_dir = output / "quadrupole_trajectory"
    case_dir.mkdir(parents=True, exist_ok=True)
    source_config = (
        campaign_root / "PV-09/PV-09.independent_fem/config"
        / "PV-09.independent_fem.json"
    )
    config = json.loads(source_config.read_text(encoding="utf-8"))
    config["fieldsolver"]["element_order"] = 2
    levels = (
        ("level_1", 21, 9, 0.000150, 0.000250),
        ("level_2", 41, 17, 0.000075, 0.000125),
        ("level_3", 81, 33, 0.0000375, 0.0000625),
    )
    field_paths = {
        label: case_dir / f"quadrupole_p2_{label}.h5"
        for label, *_ in levels
    }
    config["fieldsolver"]["outputs"] = [
        {
            "id": label,
            "kind": "cartesian_field_array",
            "path": str(field_paths[label]),
            "grid": {
                "x_m": np.linspace(-0.0015, 0.0015, xy_count).tolist(),
                "y_m": np.linspace(-0.0015, 0.0015, xy_count).tolist(),
                "z_m": np.linspace(0.009, 0.011, z_count).tolist(),
            },
        }
        for label, xy_count, z_count, _, _ in levels
    ]
    config_path = case_dir / "fieldsolver.json"
    config_path.write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
    process = run_command(
        [str(fieldsolver), "--config", str(config_path.resolve())],
        cwd=case_dir,
        stdout=case_dir / "fieldsolver.stdout.log",
        stderr=case_dir / "fieldsolver.stderr.log",
        timeout_s=1800.0,
        env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
             "MKL_NUM_THREADS": "1"},
    )
    if (process.timed_out or process.returncode != 0
            or any(not path.exists() for path in field_paths.values())):
        raise RuntimeError("P2 quadrupole FieldSolver trajectory field generation failed")

    positions0 = np.asarray([
        [-0.0005, -0.0003, 0.0100],
        [-0.0004, 0.0005, 0.0102],
        [0.0003, -0.0005, 0.0098],
        [0.0005, 0.0004, 0.0101],
    ])
    velocities0 = np.zeros_like(positions0)
    ion_cloud = case_dir / "ions.json"
    ion_cloud.write_text(json.dumps({
        "ions": [
            {"species": "H3O+", "pos": position.tolist(),
             "vel": velocity.tolist(), "birth_time": 0.0}
            for position, velocity in zip(positions0, velocities0)
        ]
    }, indent=2) + "\n", encoding="utf-8")
    dt_s = 2e-10
    steps = 100
    field_scale = 1.0
    geometry_config = config["fieldsolver"]["geometry"]
    if "mesh_file" in geometry_config:
        mesh_path = Path(geometry_config["mesh_file"])
        electrode_groups = {
            item["id"]: item.get("physical_group", item["id"])
            for item in geometry_config.get("electrodes", [])
        }
    else:
        geometry_path = Path(geometry_config["path"])
        geometry = json.loads(geometry_path.read_text(encoding="utf-8"))
        mesh_path = Path(geometry["mesh_file"])
        if not mesh_path.is_absolute():
            mesh_path = geometry_path.parent / mesh_path
        electrode_groups = {
            item["id"]: item.get("physical_group", item["id"])
            for item in geometry.get("electrodes", [])
        }
    mesh = load_gmsh_tet_mesh(mesh_path)
    boundary_values = {
        electrode_groups.get(item["target"], item["target"]): float(
            item["potential_V"])
        for item in config["fieldsolver"]["boundaries"]
        if item["type"] == "dirichlet"
    }
    solution = solve_dirichlet_laplace(mesh, 2, boundary_values)
    species = json.loads((ROOT / "data/species_database_v1.json").read_text(
        encoding="utf-8"))["species"]["H3O+"]
    mass_kg = float(species["mass_amu"]) * 1.66053906660e-27
    charge_c = float(species["charge"]) * 1.602176634e-19
    acceleration_scale = charge_c / mass_kg

    def direct_electric(points: np.ndarray) -> np.ndarray:
        return field_scale * evaluate_solution(solution, points)[1]

    direct_positions, direct_velocities, direct_stages = integrate_python_rk4(
        positions0, velocities0, dt_s, steps, acceleration_scale, direct_electric)
    direct_displacement = np.linalg.norm(
        direct_positions - direct_positions[0:1], axis=-1)
    direct_speed = np.linalg.norm(direct_velocities, axis=-1)
    displacement_scale = max(float(np.max(direct_displacement)), 1e-30)
    speed_scale = max(float(np.max(direct_speed)), 1e-30)
    direct_phi_initial = field_scale * evaluate_solution(
        solution, direct_positions[0])[0]

    table_rows: list[dict[str, Any]] = []
    result_rows: list[dict[str, Any]] = []
    artifacts = [config_path, ion_cloud, *field_paths.values()]
    for label, _, _, dx_m, dz_m in levels:
        field_path = field_paths[label]
        sampler = load_fieldarray_sampler(field_path)

        def fieldarray_electric(points: np.ndarray) -> np.ndarray:
            sampled = sampler(points)
            return field_scale * np.column_stack(
                [sampled[name] for name in ("Ex", "Ey", "Ez")])

        trajectory_dir = case_dir / f"runtime_{label}"
        trajectory_path = trajectory_dir / "trajectory.h5"
        runtime_config = {
            "simulation": {
                "total_time_s": dt_s * steps, "dt_s": dt_s,
                "write_interval": 1, "integrator": "RK4",
                "enable_gpu": False, "enable_openmp": False, "rng_seed": 42,
            },
            "physics": {
                "collision_model": "NoCollisions", "enable_reactions": False,
                "enable_space_charge": False,
            },
            "output": {
                "folder": str(trajectory_dir), "trajectory_file": "trajectory.h5",
                "print_progress": False,
            },
            "ions": {"from_file": str(ion_cloud)},
            "species_database": str(ROOT / "data/species_database_v1.json"),
            "domains": [{
                "name": "quadrupole_region", "instrument": "IMS",
                "geometry": {
                    "origin_m": [0.0, 0.0, 0.009], "length_m": 0.002,
                    "radius_m": 0.002,
                },
                "env": {
                    "temperature_K": 300.0, "pressure_Pa": 1.0,
                    "gas_species": "N2",
                    "gas_velocity_m_s": [0.0, 0.0, 0.0],
                },
                "fields": {"field_array_terms": [{
                    "file": str(field_path), "scale_type": "Constant",
                    "constant_V": field_scale, "outside_grid_policy": "error",
                }]},
            }],
        }
        runtime_path = case_dir / f"runtime_{label}.json"
        runtime_path.write_text(
            json.dumps(runtime_config, indent=2) + "\n", encoding="utf-8")
        runtime = run_command(
            [str(icarion_main), str(runtime_path.resolve())],
            cwd=case_dir,
            stdout=case_dir / f"runtime_{label}.stdout.log",
            stderr=case_dir / f"runtime_{label}.stderr.log",
            timeout_s=120.0,
            env={**os.environ, "OMP_NUM_THREADS": "1",
                 "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"},
        )
        if runtime.timed_out or runtime.returncode != 0 or not trajectory_path.exists():
            raise RuntimeError(f"P2 quadrupole Runtime trajectory failed: {label}")
        observed = load_trajectory_hdf5(trajectory_path)
        # Reintegrate both independent paths at the actual accepted times. A
        # roundoff-sized terminal step may add a frame; equal array sizes alone
        # do not establish equal physical times. No interpolation or frame drop.
        direct_positions, direct_velocities, direct_stages = integrate_python_rk4(
            positions0, velocities0, dt_s, steps, acceleration_scale,
            direct_electric, sample_times_s=observed.time)
        direct_phi_final = field_scale * evaluate_solution(solution, direct_positions[-1])[0]
        direct_kinetic_delta = 0.5 * mass_kg * (
            np.sum(direct_velocities[-1] ** 2, axis=1)
            - np.sum(direct_velocities[0] ** 2, axis=1))
        direct_work_residual = float(np.max(np.abs(
            direct_kinetic_delta - charge_c * (direct_phi_initial - direct_phi_final))))
        sampled_started = time.perf_counter()
        array_positions, array_velocities, array_stages = integrate_python_rk4(
            positions0, velocities0, dt_s, steps, acceleration_scale,
            fieldarray_electric, sample_times_s=observed.time)
        python_sampling_seconds = time.perf_counter() - sampled_started
        direct_snapshots = direct_positions[1:]
        direct_velocity_snapshots = direct_velocities[1:]
        array_snapshots = array_positions[1:]
        array_velocity_snapshots = array_velocities[1:]
        if observed.positions.shape != direct_snapshots.shape:
            raise RuntimeError("quadrupole trajectory shapes differ")

        stage_points = np.concatenate([direct_stages, array_stages])
        direct_stage_field = direct_electric(stage_points)
        array_stage_field = fieldarray_electric(stage_points)
        stage_delta = np.linalg.norm(
            array_stage_field - direct_stage_field, axis=1)
        field_stage_metrics = {
            "rk_stage_point_count": float(stage_points.shape[0]),
            "rk_stage_field_error_max_V_per_m": float(np.max(stage_delta)),
            "rk_stage_field_error_rms_V_per_m": float(
                np.sqrt(np.mean(stage_delta ** 2))),
            "rk_stage_field_error_rel_L2": float(
                np.linalg.norm(array_stage_field - direct_stage_field)
                / max(float(np.linalg.norm(direct_stage_field)), 1e-30)),
        }
        comparisons = {
            **trajectory_comparison(
                direct_snapshots, direct_velocity_snapshots,
                array_snapshots, array_velocity_snapshots,
                displacement_scale, speed_scale, "A_vs_B"),
            **trajectory_comparison(
                array_snapshots, array_velocity_snapshots,
                observed.positions, observed.velocities,
                displacement_scale, speed_scale, "B_vs_C"),
            **trajectory_comparison(
                direct_snapshots, direct_velocity_snapshots,
                observed.positions, observed.velocities,
                displacement_scale, speed_scale, "A_vs_C"),
        }
        array_phi_initial = field_scale * sampler(array_positions[0])["phi"]
        array_phi_final = field_scale * sampler(array_positions[-1])["phi"]
        array_kinetic_delta = 0.5 * mass_kg * (
            np.sum(array_velocities[-1] ** 2, axis=1)
            - np.sum(array_velocities[0] ** 2, axis=1))
        observed_phi_final = field_scale * sampler(observed.positions[-1])["phi"]
        observed_kinetic_delta = 0.5 * mass_kg * (
            np.sum(observed.velocities[-1] ** 2, axis=1)
            - np.sum(observed.velocities[0] ** 2, axis=1))
        with h5py.File(field_path, "r") as handle:
            field_sampling_seconds = float(
                handle.attrs["field_sampling_seconds"])
        survival_difference = float(np.count_nonzero(~observed.active))
        row = {
            "level": label,
            "dx_m": dx_m,
            "dy_m": dx_m,
            "dz_m": dz_m,
            "mass_kg": mass_kg,
            "charge_C": charge_c,
            "dt_s": dt_s,
            "step_count": steps,
            "runtime_frame_count": len(observed.time),
            "requested_end_time_s": dt_s * steps,
            "observed_end_time_s": float(observed.time[-1]),
            "field_scale": field_scale,
            **field_stage_metrics,
            **comparisons,
            "status_survival_difference_count": survival_difference,
            "A_work_energy_residual_max_J": direct_work_residual,
            "B_work_energy_residual_max_J": float(np.max(np.abs(
                array_kinetic_delta
                - charge_c * (array_phi_initial - array_phi_final)))),
            "C_work_energy_residual_max_J": float(np.max(np.abs(
                observed_kinetic_delta
                - charge_c * (array_phi_initial - observed_phi_final)))),
            "field_array_size_bytes": field_path.stat().st_size,
            "field_sampling_seconds": field_sampling_seconds,
            "python_fieldarray_rk4_seconds": python_sampling_seconds,
            "runtime_seconds": runtime.seconds,
        }
        table_rows.append(row)
        accuracy_limits: dict[str, float] = {}
        accuracy_status = "DIAG"
        if label == "level_3":
            accuracy_limits = {
                "A_vs_C_normalized_position_max": 0.005,
                "A_vs_C_normalized_velocity_max": 0.005,
                "status_survival_difference_count": 0.0,
            }
            accuracy_status = "PASS" if (
                row["A_vs_C_normalized_position_max"] <= 0.005
                and row["A_vs_C_normalized_velocity_max"] <= 0.005
                and survival_difference == 0.0
            ) else "FAIL"
        result_rows.append(result_row(
            f"P2-B.accuracy.quadrupole_trajectory.{label}",
            accuracy_status,
            {key: float(value) for key, value in row.items()
             if key not in ("level",)},
            accuracy_limits,
            "explicit three-dimensional FieldArray resolution study",
            {"field_array": str(field_path.relative_to(ROOT)),
             "trajectory": str(trajectory_path.relative_to(ROOT))},
        ))
        runtime_metrics = {
            key: float(value) for key, value in comparisons.items()
            if key.startswith("B_vs_C_")
        }
        runtime_metrics["status_survival_difference_count"] = survival_difference
        runtime_limits = {
            "B_vs_C_normalized_position_max": 1e-8,
            "B_vs_C_normalized_velocity_max": 1e-8,
            "status_survival_difference_count": 0.0,
        }
        runtime_pass = (
            runtime_metrics["B_vs_C_normalized_position_max"] <= 1e-8
            and runtime_metrics["B_vs_C_normalized_velocity_max"] <= 1e-8
            and survival_difference == 0.0
        )
        result_rows.append(result_row(
            f"P2-B.functional.quadrupole_runtime_parity.{label}",
            "PASS" if runtime_pass else "FAIL",
            runtime_metrics,
            runtime_limits,
            "same FieldArray and RK4 inputs: Python versus ICARION Runtime",
        ))
        artifacts.extend([runtime_path, trajectory_path])

    position_errors = [
        row["A_vs_C_normalized_position_max"] for row in table_rows]
    velocity_errors = [
        row["A_vs_C_normalized_velocity_max"] for row in table_rows]
    position_increases = [
        max(0.0, position_errors[index + 1] - position_errors[index])
        for index in range(len(position_errors) - 1)
    ]
    velocity_increases = [
        max(0.0, velocity_errors[index + 1] - velocity_errors[index])
        for index in range(len(velocity_errors) - 1)
    ]
    refinement_metrics = {
        "position_level_1_to_2_increase": position_increases[0],
        "position_level_2_to_3_increase": position_increases[1],
        "velocity_level_1_to_2_increase": velocity_increases[0],
        "velocity_level_2_to_3_increase": velocity_increases[1],
    }
    monotonic = max(refinement_metrics.values()) <= 1e-15
    result_rows.append(result_row(
        "P2-B.accuracy.quadrupole_trajectory.refinement",
        "PASS" if monotonic else "FAIL",
        refinement_metrics,
        {key: 0.0 for key in refinement_metrics},
        (
            "three-level total trajectory error is monotonic"
            if monotonic else
            "non-monotonic behavior retained quantitatively; see A/C errors "
            f"position={position_errors}, velocity={velocity_errors}"
        ),
    ))
    table_path = output / "p2_b_quadrupole_trajectory_convergence.csv"
    with table_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=tuple(table_rows[0]))
        writer.writeheader()
        writer.writerows(table_rows)
    decomposition_path = output / "p2_b_trajectory_decomposition.csv"
    shutil.copy2(table_path, decomposition_path)
    metadata_path = output / "p2_b_quadrupole_trajectory.json"
    metadata_path.write_text(json.dumps({
        "comparison_contract": {
            "A": "independent direct P2 field plus Python RK4",
            "B": "FieldArray trilinear stored-field sampler plus the same Python RK4",
            "C": "ICARION Runtime FieldArray plus C++ RK4",
        },
        "independent_reference_metadata": solution.metadata,
        "maximum_direct_displacement_m": displacement_scale,
        "maximum_direct_speed_m_per_s": speed_scale,
        "solve_once_sample_many": True,
        "fieldsolver_process_seconds": process.seconds,
        "grids": table_rows,
    }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    artifacts.extend([table_path, decomposition_path, metadata_path])
    return result_rows, artifacts


def write_summary(output: Path, results: list[dict[str, Any]]) -> None:
    rows = []
    for result in results:
        metrics = result.get("metrics", {})
        if not metrics:
            rows.append({
                "case": result["case"], "metric": "", "value": "",
                "limit": "", "status": result["status"],
                "reason": result.get("reason", ""),
            })
        for metric, value in sorted(metrics.items()):
            rows.append({
                "case": result["case"], "metric": metric, "value": value,
                "limit": result.get("limits", {}).get(metric, ""),
                "status": result["status"], "reason": result.get("reason", ""),
            })
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("case", "metric", "value", "limit", "status", "reason"))
        writer.writeheader()
        writer.writerows(rows)


def functional_physical_rows(
    physical_results: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    by_case = {str(result["case"]): result for result in physical_results}

    def selected(case: str, metrics: tuple[str, ...]) -> tuple[dict[str, float], dict[str, float]]:
        result = by_case[case]
        values = {metric: float(result["metrics"][metric]) for metric in metrics}
        limits = {metric: float(result["limits"][metric]) for metric in metrics}
        return values, limits

    def gated(case: str, metrics: tuple[str, ...], target: str) -> dict[str, Any]:
        try:
            values, limits = selected(case, metrics)
            passed = all(
                math.isfinite(values[metric]) and values[metric] <= limits[metric]
                for metric in metrics
            )
            return result_row(target, "PASS" if passed else "FAIL", values, limits)
        except (KeyError, TypeError, ValueError) as exc:
            return result_row(target, "FAIL", {}, reason=f"missing functional metric: {exc}")

    rows = [
        gated(
            "PV-01.tet_fem",
            ("phi_nLinf", "E_rel_L2", "E_transverse_max_abs"),
            "P2-B.functional.affine_exactness",
        ),
        gated(
            "PV-05.tet_fem",
            ("E_rel_L2", "recovered_normal_derivative_rel_error",
             "sign_reversal_max_abs"),
            "P2-B.functional.neumann",
        ),
    ]
    floating_signed = (
        "PV-06.floating_q_tet_fem.+Q",
        "PV-06.floating_q_tet_fem.-Q",
    )
    for target, metrics in (
        (
            "P2-B.functional.floating_voltage_equipotential",
            ("floating_voltage_abs_error", "equipotential_range",
             "floating_fit_residual_max"),
        ),
        (
            "P2-B.functional.floating_charge",
            ("charge_rel_error_radius_1", "charge_rel_error_radius_2",
             "charge_radius_consistency"),
        ),
    ):
        values: dict[str, float] = {}
        limits: dict[str, float] = {}
        passed = True
        try:
            for case in floating_signed:
                case_values, case_limits = selected(case, metrics)
                for metric in metrics:
                    key = f"{case.rsplit('.', 1)[-1]}.{metric}"
                    values[key] = case_values[metric]
                    limits[key] = case_limits[metric]
                    passed = passed and math.isfinite(case_values[metric])
                    passed = passed and case_values[metric] <= case_limits[metric]
        except (KeyError, TypeError, ValueError):
            passed = False
        rows.append(result_row(target, "PASS" if passed else "FAIL", values, limits))

    sign_case = by_case.get("PV-06.floating_q_tet_fem", {})
    sign_limits = {
        "phi_sign_reversal_max_abs": 0.002,
        "E_sign_reversal_max_abs": 0.2,
        "charge_sign_reversal_radius_1_abs_C": 1e-14,
        "charge_sign_reversal_radius_2_abs_C": 1e-14,
        "charge_sign_reversal_consistency_C": 1e-14,
    }
    sign_values = {
        metric: float(sign_case.get("metrics", {}).get(metric, math.nan))
        for metric in sign_limits
    }
    rows.append(result_row(
        "P2-B.functional.floating_sign_reversal",
        "PASS" if all(
            math.isfinite(sign_values[metric])
            and sign_values[metric] <= sign_limits[metric]
            for metric in sign_limits
        ) else "FAIL",
        sign_values,
        sign_limits,
    ))
    rows.append(result_row(
        "P2-B.functional.direct_superposition",
        "PASS" if by_case.get("PV-07.tet_fem", {}).get("status") == "PASS"
        else "FAIL",
        dict(by_case.get("PV-07.tet_fem", {}).get("metrics", {})),
        dict(by_case.get("PV-07.tet_fem", {}).get("limits", {})),
    ))
    rows.append(result_row(
        "P2-B.functional.runtime_composition",
        "PASS" if by_case.get("PV-07.runtime_composition", {}).get("status") == "PASS"
        else "FAIL",
        dict(by_case.get("PV-07.runtime_composition", {}).get("metrics", {})),
        dict(by_case.get("PV-07.runtime_composition", {}).get("limits", {})),
    ))
    return rows


def test_result_row(case: str, receipt: Path, identity: dict[str, Any]) -> dict[str, Any]:
    try:
        read_receipt(receipt, identity=identity)
        passed, reason = True, ""
    except (ValueError, OSError) as exc:
        passed, reason = False, str(exc)
    return result_row(
        case,
        "PASS" if passed else "FAIL",
        {"completed": float(passed)},
        {"completed": 1.0},
        reason=reason,
        artifacts={"receipt": str(receipt.relative_to(ROOT))},
    )


def provenance_result(
    roots: list[Path],
    expected_commit: str,
    fieldsolver: Path,
    icarion_main: Path,
    physical_results: list[dict[str, Any]],
    *,
    diagnostic: bool = False,
) -> dict[str, Any]:
    missing_hash: list[str] = []
    mismatched_hash: list[str] = []
    fieldarrays = 0
    for root in roots:
        for path in root.rglob("*.h5"):
            try:
                with h5py.File(path, "r") as handle:
                    if handle.attrs.get("icarion_artifact_type") != "field_array":
                        continue
                    fieldarrays += 1
                    embedded = str(handle.attrs.get("git_hash", ""))
                    if not embedded:
                        missing_hash.append(str(path))
                    elif not expected_commit.startswith(embedded):
                        mismatched_hash.append(f"{path}:{embedded}")
            except OSError as exc:
                missing_hash.append(f"unreadable HDF5 {path}: {exc}")
    clean = not subprocess.check_output(
        ["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()
    produced = {str(result["case"]) for result in physical_results}
    missing_results = sorted(set(PHYSICAL_EXPECTED) - produced)
    process_failures = [
        str(result["case"])
        for result in physical_results
        if any(token in str(result.get("reason", "")).lower()
               for token in ("timed out", "did not create", "exited with code"))
    ]
    metrics = {
        "source_clean": float(clean),
        "fieldarray_count": float(fieldarrays),
        "missing_git_hash_count": float(len(missing_hash)),
        "mismatched_git_hash_count": float(len(mismatched_hash)),
        "fieldsolver_sha256_present": float(bool(sha256(fieldsolver))),
        "icarion_main_sha256_present": float(bool(sha256(icarion_main))),
        "missing_mandatory_result_count": float(len(missing_results)),
        "process_failure_count": float(len(process_failures)),
    }
    passed = (
        (clean or diagnostic) and fieldarrays > 0 and not missing_hash and not mismatched_hash
        and fieldsolver.is_file() and icarion_main.is_file()
        and not missing_results and not process_failures
    )
    return result_row(
        "P2-B.functional.process_and_provenance",
        "PASS" if passed else "FAIL",
        metrics,
        {
            "source_clean": 1.0,
            "missing_git_hash_count": 0.0,
            "mismatched_git_hash_count": 0.0,
        },
        reason="; ".join([
            *missing_hash, *mismatched_hash,
            *(f"missing result {case}" for case in missing_results),
            *(f"process failure {case}" for case in process_failures),
        ]),
    )


def run(args: argparse.Namespace) -> int:
    from release_acceptance import read_json, verify_stage, verify_supplement, verify_test

    run_root = args.validation_run.resolve()
    identity = read_json(run_root / "identity.json")
    # No historical/log-only evidence may enter the closure execution path.
    for stage in ("build", "cpp", "python", "p1", "p2", "supplement"):
        verify_stage(run_root, stage, identity)
    for suite in ("cpp", "python"):
        verify_test(run_root, suite, identity)
    verify_supplement(run_root / "supplement", identity,
                      diagnostic=identity.get("diagnostic", False))
    args.campaign_root = run_root / "p2"
    args.p1_compatibility_root = run_root / "p1"
    args.fieldsolver = run_root / "compiled/src/fieldsolver"
    args.icarion_main = run_root / "compiled/src/icarion_main"
    args.output_dir = run_root / "closure"
    args.cpp_test_log = run_root / "cpp/console.log"
    args.python_test_log = run_root / "python/console.log"
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    fieldsolver = args.fieldsolver.resolve()
    icarion_main = args.icarion_main.resolve()
    inputs = [args.campaign_root.resolve()]
    if args.p1_compatibility_root is not None:
        inputs.append(args.p1_compatibility_root.resolve())
    results = load_results(inputs[:1])
    if len(inputs) > 1:
        p1_results = load_results(inputs[1:])
        for result in p1_results:
            result["case"] = f"P1-compatibility.{result['case']}"
        results.extend(p1_results)
    results.extend(functional_physical_rows(results))
    write_point_evidence(
        output / "p2_b_neumann_per_point.csv",
        {
            "neumann.+g": inputs[0] / "PV-05/field/PV-05.tet_fem.g_pos.h5",
            "neumann.-g": inputs[0] / "PV-05/field/PV-05.tet_fem.g_neg.h5",
        },
    )
    write_point_evidence(
        output / "p2_b_floating_per_point.csv",
        {
            "floating.+Q": inputs[0] / "PV-06/field/PV-06.floating_q_tet_fem.q_pos.h5",
            "floating.-Q": inputs[0] / "PV-06/field/PV-06.floating_q_tet_fem.q_neg.h5",
        },
    )
    write_superposition(output / "p2_b_superposition_per_point.csv", inputs[0])
    write_resource_report(output / "p2_b_resource_report.csv", inputs)
    independent_rows, _ = write_independent_reference(output, fieldsolver)
    results.extend(independent_rows)
    trajectory_rows, _ = write_quadrupole_trajectory(
        output, inputs[0], fieldsolver, icarion_main)
    results.extend(trajectory_rows)
    ez_rows, _ = write_ez_review(output, inputs[0], fieldsolver)
    results.extend(ez_rows)
    for source, destination in (
        (args.cpp_test_log.resolve(), output / "p2_b_cpp_tests.log"),
        (args.python_test_log.resolve(), output / "p2_b_python_tests.log"),
    ):
        shutil.copy2(source, destination)

    source_commit = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    results.extend([
        test_result_row(
            "P2-B.functional.cpp_tests",
            run_root / "cpp/receipt.json",
            identity,
        ),
        test_result_row(
            "P2-B.functional.python_tests",
            run_root / "python/receipt.json",
            identity,
        ),
        provenance_result(
            [*inputs, output],
            source_commit,
            fieldsolver,
            icarion_main,
            results,
            diagnostic=identity.get("diagnostic", False),
        ),
    ])
    decision = classify(results)
    release_verdict = (
        "P2_B_CLOSURE_PASS"
        if decision == DECISIONS[0]
        and all(result.get("status") != "FAIL" for result in results)
        else "P2_B_CLOSURE_FAIL"
    )
    write_summary(output / "p2_b_summary.csv", results)
    (output / "p2_b_summary.json").write_text(
        json.dumps({"decision": decision, "results": results}, indent=2,
                   sort_keys=True) + "\n",
        encoding="utf-8",
    )
    manifest = {
        "schema_version": "1.0.0",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "source_commit": source_commit,
        "source_dirty": bool(subprocess.check_output(
            ["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
        "decision": decision,
        "release_verdict": release_verdict,
        "inputs": {
            str(path.relative_to(ROOT)): sha256(path / "summary.json")
            for path in inputs
        },
        "source_files": {
            path: sha256(ROOT / path) for path in PROVENANCE_FILES
        },
        "executables": {
            "fieldsolver_path": str(fieldsolver),
            "fieldsolver_sha256": sha256(fieldsolver),
            "icarion_main_path": str(icarion_main),
            "icarion_main_sha256": sha256(icarion_main),
            "geometry_builder": sha256(ROOT / "tools/fieldsolver_geometry_build.py"),
        },
        "artifacts": {
            str(path.relative_to(output)): sha256(path)
            for path in sorted(output.iterdir()) if path.is_file()
        },
    }
    (output / "p2_b_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    failures = [result for result in results if result["status"] == "FAIL"]
    lines = [
        "# Production P2-B Electrostatics Evidence",
        "",
        f"Decision: `{decision}`",
        "",
        "The P1 default and all committed physical thresholds are unchanged.",
        "",
        "## Physical result",
        "",
    ]
    lines.extend(
        f"- `{result['case']}`: {result.get('reason', 'failed')}"
        for result in failures
    )
    if not failures:
        lines.append("- All selected physical gates pass.")
    lines.extend([
        "",
        "## Ez metric review",
        "",
        "The approved mandatory gate is `Ez_azimuthal_rel_range <= 0.01`, "
        "normalized by the characteristic field used for tangential metrics.",
        "The absolute Ez range, RMS and p95 remain mandatory finite diagnostics. "
        "Direct C++ versus independent P2 parity is evaluated only on points with "
        f"minimum barycentric coordinate >= {EZ_PARITY_BARYCENTRIC_MARGIN:.2f}.",
        "",
        decision,
        "",
    ])
    (output / "p2_b_report.md").write_text("\n".join(lines), encoding="utf-8")
    campaign_evidence = json.loads(
        (inputs[0] / "release_evidence.json").read_text(encoding="utf-8"))
    (output / "release_evidence.json").write_text(
        json.dumps({
            "schema_version": "1.0.0",
            "release_verdict": release_verdict,
            "p2_classification": decision,
            "source_commit": source_commit,
            "source_dirty": manifest["source_dirty"],
            "physical_campaign": campaign_evidence,
            "p2_closure_results": results,
        }, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    campaign_report = (
        inputs[0] / "release_report.md").read_text(encoding="utf-8")
    (output / "release_report.md").write_text(
        "\n".join([
            "# ICARION FieldSolver v1.2 Release Closure",
            "",
            f"P2 classification: `{decision}`",
            "",
            "The relative Ez gate is approved; absolute Ez range, RMS and p95 "
            "remain mandatory finite diagnostics. The rotational-FD potential "
            "observed-order floor is 1.5 for the reviewed finite refinement range.",
            "",
            "## Physical Campaign",
            "",
            campaign_report.rstrip(),
            "",
            "## Final Verdict",
            "",
            release_verdict,
            "",
        ]),
        encoding="utf-8",
    )
    manifest["artifacts"] = {
        str(path.relative_to(output)): sha256(path)
        for path in sorted(output.rglob("*"))
        if path.is_file() and path.name != "p2_b_manifest.json"
    }
    (output / "p2_b_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(decision)
    print(release_verdict)
    return 0 if release_verdict.endswith("_PASS") else 1


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--validation-run", type=Path, required=True,
                        help="Versioned run directory created by run_release_acceptance.py")
    return parser.parse_args()


if __name__ == "__main__":
    raise SystemExit(run(parse_args()))
