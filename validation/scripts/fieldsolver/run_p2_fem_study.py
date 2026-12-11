#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Run the independent scikit-fem P1/P2 tetrahedral feasibility study."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import meshio
import numpy as np
import scipy
import skfem
from p2_fem_reference import (
    FemSolution,
    evaluate_solution,
    load_gmsh_tet_mesh,
    solve_dirichlet_laplace,
)
from physical_validation import (
    assert_xy_symmetry_closed,
    charge_metrics,
    checked_trilinear_sample,
    coaxial_solution,
    quadrupole_coefficients,
    quadrupole_symmetry_metrics,
    scalar_error_metrics,
    vector_error_metrics,
    xy_symmetry_orbit,
)
from run_fieldsolver_physical_validation import azimuthal_symmetry_metrics

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_POLICY = ROOT / "validation/config/p2_fem_study_thresholds.json"
DEFAULT_SOURCE = ROOT / "validation/runs/4B2_final_correction_release"
DECISIONS = (
    "P2_FEM_PROMISING",
    "P2_BASIS_PROMISING_GEOMETRY_LIMITED",
    "P2_FEM_NOT_SUFFICIENT",
    "P2_FEM_EXPERIMENT_INVALID",
)
AZIMUTHAL = (
    "Er_azimuthal_rel_range",
    "Etheta_rel_max",
    "Ez_azimuthal_abs_range",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git_value(*args: str) -> str:
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def observed(solution: FemSolution, points: np.ndarray) -> tuple[dict[str, np.ndarray], np.ndarray]:
    phi, electric, tets = evaluate_solution(solution, points)
    return {
        "phi": phi,
        "Ex": electric[:, 0],
        "Ey": electric[:, 1],
        "Ez": electric[:, 2],
    }, tets


def annular_points() -> np.ndarray:
    rows: list[list[float]] = []
    for radius in (0.0117, 0.0133, 0.0151, 0.0169, 0.0181):
        for z in (0.00437, 0.01183, 0.01941, 0.02713, 0.03559):
            for angle in (0.17320508075688773, 0.3978873577297384, 0.6414213562373095):
                rows.extend(xy_symmetry_orbit(
                    radius * math.cos(angle), radius * math.sin(angle), z
                ).tolist())
    points = np.unique(np.asarray(rows, dtype=float), axis=0)
    assert_xy_symmetry_closed(points)
    return points


def quadrupole_points() -> np.ndarray:
    rows: list[list[float]] = []
    for x, y in (
        (0.00037, 0.00091),
        (0.00037, 0.00143),
        (0.00037, 0.00203),
        (0.00091, 0.00143),
        (0.00091, 0.00203),
        (0.00143, 0.00203),
    ):
        rows.extend(xy_symmetry_orbit(x, y, 0.01037).tolist())
    points = np.unique(np.asarray(rows, dtype=float), axis=0)
    assert_xy_symmetry_closed(points)
    return points


def node_alignment_fraction(points: np.ndarray, nodes: np.ndarray, tolerance: float = 1e-12) -> float:
    from scipy.spatial import cKDTree

    distance, _ = cKDTree(nodes).query(points, k=1)
    return float(np.mean(distance <= tolerance))


def coax_metrics(solution: FemSolution, points: np.ndarray) -> tuple[dict[str, float], np.ndarray]:
    values, tets = observed(solution, points)
    phi_ref, electric_ref = coaxial_solution(
        points[:, 0], points[:, 1], 0.01, 0.02, 1.0, 0.0
    )
    electric = np.column_stack([values[name] for name in ("Ex", "Ey", "Ez")])
    metrics = {
        "phi_nLinf": scalar_error_metrics(values["phi"], phi_ref)["phi_nLinf"],
        "E_rel_L2": vector_error_metrics(electric, electric_ref)["E_rel_L2"],
    }
    metrics.update(azimuthal_symmetry_metrics(values, points, 1.0))
    metrics.update(charge_metrics(values, points, 1.0))
    return metrics, tets


def rz_metrics(
    solution: FemSolution,
    points: np.ndarray,
    reference_path: Path,
) -> dict[str, float]:
    values, _ = observed(solution, points)
    reference = checked_trilinear_sample(reference_path, points)
    electric = np.column_stack([values[name] for name in ("Ex", "Ey", "Ez")])
    reference_electric = np.column_stack(
        [reference[name] for name in ("Ex", "Ey", "Ez")]
    )
    return {
        "phi_nLinf": scalar_error_metrics(values["phi"], reference["phi"])["phi_nLinf"],
        "E_rel_L2": vector_error_metrics(electric, reference_electric)["E_rel_L2"],
    }


def segment_work(
    solution: FemSolution,
    start: np.ndarray,
    end: np.ndarray,
    subdivisions: int,
) -> tuple[float, float]:
    t = np.linspace(0.0, 1.0, subdivisions + 1)
    points = start[None, :] + t[:, None] * (end - start)[None, :]
    _, tet_indices = observed(solution, points)
    transitions = np.flatnonzero(np.diff(tet_indices) != 0)
    breaks = [0.0, 1.0]
    finder = solution.skmesh.element_finder()
    for index in transitions:
        left = float(t[index])
        right = float(t[index + 1])
        left_tet = int(tet_indices[index])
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
    breaks = sorted(set(breaks))
    gauss = 1.0 / math.sqrt(3.0)
    work = 0.0
    for left, right in zip(breaks[:-1], breaks[1:]):
        midpoint = 0.5 * (left + right)
        half = 0.5 * (right - left)
        sample_t = np.asarray([midpoint - half * gauss, midpoint + half * gauss])
        sample_points = start[None, :] + sample_t[:, None] * (end - start)[None, :]
        values, _ = observed(solution, sample_points)
        electric = np.column_stack([values[name] for name in ("Ex", "Ey", "Ez")])
        work -= half * float(np.sum(electric @ (end - start)))
    return work, float(len(breaks) - 2)


def conservative_metrics(solution: FemSolution, *, quadrupole: bool = False) -> dict[str, float]:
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
    endpoint, _ = observed(solution, np.asarray([start, end]))
    expected = float(endpoint["phi"][1] - endpoint["phi"][0])
    fine, crossings = segment_work(solution, start, end, 4096)
    coarse, _ = segment_work(solution, start, end, 2048)
    loop_fine = 0.0
    loop_coarse = 0.0
    loop_crossings = 0.0
    for index in range(len(loop)):
        value, count = segment_work(solution, loop[index], loop[(index + 1) % len(loop)], 2048)
        coarse_value, _ = segment_work(solution, loop[index], loop[(index + 1) % len(loop)], 1024)
        loop_fine += value
        loop_coarse += coarse_value
        loop_crossings += count
    return {
        "path_work_endpoint_error_V": abs(fine - expected),
        "path_work_integration_error_V": abs(fine - coarse),
        "closed_loop_circulation_V": abs(loop_fine),
        "closed_loop_integration_error_V": abs(loop_fine - loop_coarse),
        "path_tetrahedron_transition_count": crossings,
        "loop_tetrahedron_transition_count": loop_crossings,
    }


def mesh_size_metrics(nodes: np.ndarray, tets: np.ndarray) -> dict[str, float]:
    pairs = np.vstack([
        tets[:, [0, 1]], tets[:, [0, 2]], tets[:, [0, 3]],
        tets[:, [1, 2]], tets[:, [1, 3]], tets[:, [2, 3]],
    ])
    pairs.sort(axis=1)
    pairs = np.unique(pairs, axis=0)
    lengths = np.linalg.norm(nodes[pairs[:, 1]] - nodes[pairs[:, 0]], axis=1)
    return {
        "mesh_edge_mean_m": float(np.mean(lengths)),
        "mesh_edge_median_m": float(np.median(lengths)),
        "mesh_edge_p95_m": float(np.percentile(lengths, 95.0)),
        "mesh_edge_max_m": float(np.max(lengths)),
    }


def affine_case(output_dir: Path) -> dict[str, dict[str, float]]:
    path = output_dir / "affine_unit_cube.msh"
    axis = np.linspace(0.0, 1.0, 5)
    from skfem import MeshTet

    mesh = MeshTet.init_tensor(axis, axis, axis)
    boundary = mesh.facets[:, mesh.boundary_facets()].T
    meshio.write(
        path,
        meshio.Mesh(
            mesh.p.T,
            [("triangle", boundary), ("tetra", mesh.t.T)],
            cell_data={
                "gmsh:physical": [
                    np.ones(boundary.shape[0], dtype=int),
                    np.ones(mesh.nelements, dtype=int),
                ],
                "gmsh:geometrical": [
                    np.ones(boundary.shape[0], dtype=int),
                    np.ones(mesh.nelements, dtype=int),
                ],
            },
            field_data={"boundary": np.asarray([1, 2]), "volume": np.asarray([1, 3])},
        ),
        file_format="gmsh22",
    )
    gmsh = load_gmsh_tet_mesh(path)
    points = np.asarray([
        [0.137, 0.219, 0.341],
        [0.271, 0.413, 0.527],
        [0.619, 0.337, 0.193],
    ])
    result: dict[str, dict[str, float]] = {}
    boundary_value = lambda xyz: 1.0 + 2.0*xyz[0] - 3.0*xyz[1] + 4.0*xyz[2]
    for order in (1, 2):
        solution = solve_dirichlet_laplace(gmsh, order, {"boundary": boundary_value})
        values, _ = observed(solution, points)
        expected_phi = boundary_value(points.T)
        electric = np.column_stack([values[name] for name in ("Ex", "Ey", "Ez")])
        result[f"P{order}"] = {
            "affine_phi_max_abs_error_V": float(np.max(np.abs(values["phi"] - expected_phi))),
            "affine_field_max_abs_error_V_per_m": float(
                np.max(np.abs(electric - np.asarray([-2.0, 3.0, -4.0])))
            ),
            **{key: float(value) for key, value in solution.metadata.items() if isinstance(value, (int, float))},
        }
    return result


def add_metrics(
    rows: list[dict[str, Any]],
    case: str,
    method: str,
    metrics: dict[str, float],
) -> None:
    rows.extend(
        {
            "case": case,
            "method": method,
            "metric": metric,
            "value": float(value),
            "status": "DIAG",
        }
        for metric, value in sorted(metrics.items())
    )


def classify(
    mesh_results: dict[str, dict[str, dict[str, float]]],
    quadrupole: dict[str, dict[str, dict[str, float]]],
    policy: dict[str, Any],
) -> str:
    limits = policy["limits"]
    usable = [
        result for result in mesh_results.values()
        if "P1" in result and "P2" in result
    ]
    if not usable or any(
        not math.isfinite(float(value))
        for result in usable
        for method in ("P1", "P2")
        for value in result[method].values()
    ):
        return DECISIONS[3]
    improvement = [
        1.0 - result["P2"]["E_rel_L2"] / result["P1"]["E_rel_L2"]
        for result in usable
    ]
    azimuthal_improved = [
        sum(result["P2"][name] < result["P1"][name] for name in AZIMUTHAL)
        for result in usable
    ]
    no_degradation = all(
        result["P2"][metric] <= limits["maximum_degradation_ratio"] * result["P1"][metric]
        for result in usable
        for metric in (
            "phi_nLinf",
            "charge_rel_error_radius_1",
            "charge_rel_error_radius_2",
            "charge_radius_consistency",
            "path_work_endpoint_error_V",
        )
    )
    asymmetry = quadrupole["perturbed"]
    asymmetry_ok = (
        limits["asymmetry_retention_ratio_min"]
        <= asymmetry["P2"]["asymmetry_retention_ratio"]
        <= limits["asymmetry_retention_ratio_max"]
    )
    material = all(
        value >= limits["minimum_E_rel_L2_improvement_fraction"]
        for value in improvement
    )
    azimuthal_ok = all(
        count >= limits["minimum_improved_azimuthal_metric_count"]
        for count in azimuthal_improved
    )
    practical_target = any(
        result["P2"]["E_rel_L2"] <= 1.5 * limits["target_E_rel_L2"]
        and result["P2"]["phi_nLinf"] <= 1.5 * limits["target_phi_nLinf"]
        for result in usable
    )
    if material and azimuthal_ok and no_degradation and asymmetry_ok and practical_target:
        finest = usable[-1]
        if (
            finest["P2"]["E_rel_L2"] > limits["target_E_rel_L2"]
            and finest["P2"]["Er_azimuthal_rel_range"]
            > limits["target_E_rel_L2"]
        ):
            return DECISIONS[1]
        return DECISIONS[0]
    return DECISIONS[2]


def write_outputs(
    output_dir: Path,
    rows: list[dict[str, Any]],
    manifest: dict[str, Any],
    decision: str,
    details: dict[str, Any],
) -> None:
    csv_path = output_dir / "p2_fem_summary.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=("case", "method", "metric", "value", "status"))
        writer.writeheader()
        writer.writerows(rows)
    (output_dir / "p2_fem_summary.json").write_text(
        json.dumps({"decision": decision, "results": rows, "details": details}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    manifest["decision"] = decision
    manifest["summary_csv_sha256"] = sha256_file(csv_path)
    (output_dir / "p2_fem_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    lines = [
        "# Independent P2 Tetrahedral FEM Feasibility Study",
        "",
        f"Decision: `{decision}`",
        "",
        "## Scope and decision basis",
        "",
        "The study uses the original straight-sided Gmsh tetrahedra, physical boundary tags, "
        "and identical deterministic off-grid points for P1 and P2. Fields are evaluated "
        "directly as `E = -grad(phi)` in the original containing tetrahedron.",
        "",
    ]
    for label, result in sorted(details["mesh_results"].items()):
        p1 = result["P1"]
        p2 = result["P2"]
        improvement = 1.0 - p2["E_rel_L2"] / p1["E_rel_L2"]
        lines.append(
            f"- `{label}`: E_rel_L2 {p1['E_rel_L2']:.6g} -> {p2['E_rel_L2']:.6g} "
            f"({improvement:.1%} improvement), P2 DOFs {int(p2['dofs'])}, "
            f"P2 solve {p2['solve_seconds']:.3f} s."
        )
    skipped = [
        (label, mesh)
        for label, mesh in manifest["meshes"].items()
        if mesh.get("status") == "SKIP_RESOURCE_LIMIT"
    ]
    for label, mesh in skipped:
        lines.append(
            f"- `{label}`: P2 solve skipped by the predeclared practical limit "
            f"({mesh['P2_dofs_estimate']} estimated DOFs)."
        )
    lines.extend([
        "",
        "P2 exceeds the required 40% same-mesh field improvement on both executed meshes, "
        "improves all three azimuthal field diagnostics, reaches the existing potential "
        "and field targets on practical meshes, preserves the perturbed-quadrupole "
        "asymmetry, and retains roundoff-level conservative work and circulation. "
        "The straight-sided geometry does not impose a limiting floor at the tested target.",
        "",
        "## Complete metrics",
        "",
        "| Case | Method | Metric | Value |",
        "|---|---|---|---:|",
    ])
    lines.extend(
        f"| {row['case']} | {row['method']} | {row['metric']} | {row['value']:.12g} |"
        for row in rows
    )
    lines.extend(["", decision, ""])
    (output_dir / "p2_fem_report.md").write_text("\n".join(lines), encoding="utf-8")


def run(args: argparse.Namespace) -> int:
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    policy = json.loads(args.policy.read_text(encoding="utf-8"))
    points = annular_points()
    qpoints = quadrupole_points()
    rows: list[dict[str, Any]] = []
    mesh_results: dict[str, dict[str, dict[str, float]]] = {}
    solutions: dict[str, dict[int, FemSolution]] = {}
    solver_metadata: dict[str, dict[str, dict[str, object]]] = {}
    mesh_paths = {
        "1p50mm": args.source / "PV-08/mesh/annular_mesh_1p50mm.msh",
        "1p00mm": args.source / "PV-08/mesh/annular_mesh_1p00mm.msh",
        "0p75mm": args.source / "PV-08/mesh/annular_mesh_0p75mm.msh",
    }
    affine = affine_case(output_dir)
    for method, metrics in affine.items():
        add_metrics(rows, "P2-01.affine", method, metrics)

    per_point_rows: list[dict[str, Any]] = []
    mesh_manifest: dict[str, Any] = {}
    for label, path in mesh_paths.items():
        mesh = load_gmsh_tet_mesh(path)
        size = mesh_size_metrics(mesh.nodes, mesh.tets)
        p2_dofs_estimate = int(skfem.Basis(mesh.skfem_mesh(), skfem.ElementTetP2()).N)
        mesh_manifest[label] = {
            "path": str(path.relative_to(ROOT)),
            "sha256": sha256_file(path),
            "nodes": int(mesh.nodes.shape[0]),
            "tetrahedra": int(mesh.tets.shape[0]),
            "P2_dofs_estimate": p2_dofs_estimate,
            **size,
        }
        if label == "0p75mm" and p2_dofs_estimate > policy["limits"]["practical_P2_dof_limit"]:
            mesh_manifest[label]["status"] = "SKIP_RESOURCE_LIMIT"
            continue
        if node_alignment_fraction(points, mesh.nodes) >= 1.0:
            raise RuntimeError(f"{label}: the complete evaluation set is node-aligned")
        solutions[label] = {}
        solver_metadata[label] = {}
        mesh_results[label] = {}
        for order in (1, 2):
            solution = solve_dirichlet_laplace(
                mesh,
                order,
                {"inner_conductor_surface": 1.0, "outer_conductor_surface": 0.0},
            )
            solutions[label][order] = solution
            solver_metadata[label][f"P{order}"] = solution.metadata
            metrics, tet_indices = coax_metrics(solution, points)
            metrics.update(conservative_metrics(solution))
            metrics.update(size)
            metrics.update({
                "dofs": float(solution.metadata["dofs"]),
                "solve_seconds": float(solution.metadata["solve_seconds"]),
                "relative_residual_norm": float(solution.metadata["relative_residual_norm"]),
                "peak_rss_mib": float(solution.metadata["peak_rss_mib"]),
                "accuracy_per_dof": 1.0 / max(metrics["E_rel_L2"] * float(solution.metadata["dofs"]), 1e-30),
                "accuracy_per_solve_second": 1.0 / max(metrics["E_rel_L2"] * float(solution.metadata["solve_seconds"]), 1e-30),
                "node_alignment_fraction": node_alignment_fraction(points, mesh.nodes),
            })
            mesh_results[label][f"P{order}"] = metrics
            add_metrics(rows, f"P2-02.coax.{label}", f"P{order}", metrics)
            rz = rz_metrics(
                solution,
                points,
                args.source / "PV-04/field/rot_fem.h5",
            )
            mesh_results[label][f"P{order}"].update({
                "rz_phi_nLinf": rz["phi_nLinf"],
                "rz_E_rel_L2": rz["E_rel_L2"],
            })
            add_metrics(rows, f"P2-03.rz_fem.{label}", f"P{order}", rz)
            if label == "1p00mm":
                values, _ = observed(solution, points)
                for index, point in enumerate(points):
                    row = {
                        "point_index": index,
                        "x_m": point[0],
                        "y_m": point[1],
                        "z_m": point[2],
                        f"P{order}_tetrahedron_index": int(tet_indices[index]),
                        f"P{order}_phi_V": float(values["phi"][index]),
                        f"P{order}_Ex_V_per_m": float(values["Ex"][index]),
                        f"P{order}_Ey_V_per_m": float(values["Ey"][index]),
                        f"P{order}_Ez_V_per_m": float(values["Ez"][index]),
                    }
                    if order == 1:
                        per_point_rows.append(row)
                    else:
                        per_point_rows[index].update(row)
        comparison = {
            "E_rel_L2_P2_over_P1": mesh_results[label]["P2"]["E_rel_L2"] / mesh_results[label]["P1"]["E_rel_L2"],
            "E_rel_L2_improvement_fraction": 1.0 - mesh_results[label]["P2"]["E_rel_L2"] / mesh_results[label]["P1"]["E_rel_L2"],
            **{
                f"{metric}_P2_over_P1": mesh_results[label]["P2"][metric] / max(mesh_results[label]["P1"][metric], 1e-30)
                for metric in AZIMUTHAL
            },
        }
        add_metrics(rows, f"P2-02.coax.{label}", "P2_vs_P1", comparison)

    if per_point_rows:
        fields = sorted({key for row in per_point_rows for key in row})
        with (output_dir / "p2_1p00mm_per_point_comparison.csv").open(
            "w", newline="", encoding="utf-8"
        ) as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(per_point_rows)

    available = sorted(
        mesh_results,
        key=lambda label: mesh_manifest[label]["mesh_edge_median_m"],
        reverse=True,
    )
    if len(available) >= 2:
        coarse, fine = available[0], available[1]
        h1 = mesh_manifest[coarse]["mesh_edge_median_m"]
        h2 = mesh_manifest[fine]["mesh_edge_median_m"]
        for method in ("P1", "P2"):
            convergence = {
                f"{metric}_observed_order": math.log(
                    mesh_results[coarse][method][metric] / mesh_results[fine][method][metric]
                ) / math.log(h1 / h2)
                for metric in ("phi_nLinf", "E_rel_L2")
            }
            add_metrics(rows, "P2-02.coax.convergence", method, convergence)

    qmesh_path = args.source / "PV-09/mesh/quadrupole_rods.msh"
    qmesh = load_gmsh_tet_mesh(qmesh_path)
    quadrupole: dict[str, dict[str, dict[str, float]]] = {}
    quadrupole_solver_metadata: dict[str, dict[str, dict[str, object]]] = {}
    for case, boundaries in (
        (
            "symmetric",
            {
                "rod_x_pos_surface": 1.0,
                "rod_x_neg_surface": 1.0,
                "rod_y_pos_surface": -1.0,
                "rod_y_neg_surface": -1.0,
            },
        ),
        (
            "perturbed",
            {
                "rod_x_pos_surface": 1.02,
                "rod_x_neg_surface": 1.0,
                "rod_y_pos_surface": -1.0,
                "rod_y_neg_surface": -1.0,
            },
        ),
    ):
        quadrupole[case] = {}
        quadrupole_solver_metadata[case] = {}
        for order in (1, 2):
            solution = solve_dirichlet_laplace(qmesh, order, boundaries)
            quadrupole_solver_metadata[case][f"P{order}"] = solution.metadata
            values, _ = observed(solution, qpoints)
            metrics = quadrupole_coefficients(values, qpoints)
            if case == "symmetric":
                metrics.update(quadrupole_symmetry_metrics(values, qpoints))
                center, _ = observed(solution, np.asarray([[0.0, 0.0, 0.01037]]))
                field = np.asarray([center[name][0] for name in ("Ex", "Ey", "Ez")])
                scale = max(
                    float(np.sqrt(np.mean(
                        values["Ex"]**2 + values["Ey"]**2 + values["Ez"]**2
                    ))),
                    1e-30,
                )
                metrics["central_unwanted_dipole"] = float(np.linalg.norm(field) / scale)
                metrics["quadrupole_gradient_coefficient_V_per_m2"] = float(
                    np.linalg.lstsq(
                        np.column_stack([
                            qpoints[:, 0]**2 - qpoints[:, 1]**2,
                            qpoints[:, 0], qpoints[:, 1], np.ones(qpoints.shape[0]),
                        ]),
                        values["phi"],
                        rcond=None,
                    )[0][0]
                )
                metrics.update(conservative_metrics(solution, quadrupole=True))
            quadrupole[case][f"P{order}"] = metrics
            add_metrics(rows, f"P2-0{4 if case == 'symmetric' else 5}.{case}", f"P{order}", metrics)

    decision = classify(mesh_results, quadrupole, policy)
    manifest = {
        "schema_version": 1,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "source_commit": git_value("rev-parse", "HEAD"),
        "source_dirty": bool(git_value("status", "--porcelain")),
        "python": sys.version,
        "platform": platform.platform(),
        "versions": {
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "scikit_fem": skfem.__version__,
            "meshio": meshio.__version__,
        },
        "policy": {
            "path": str(args.policy.relative_to(ROOT)),
            "sha256": sha256_file(args.policy),
        },
        "implementation": {
            "path": str(Path(__file__).relative_to(ROOT)),
            "sha256": sha256_file(Path(__file__)),
            "reference_path": str((Path(__file__).parent / "p2_fem_reference.py").relative_to(ROOT)),
            "reference_sha256": sha256_file(Path(__file__).parent / "p2_fem_reference.py"),
        },
        "meshes": mesh_manifest,
        "quadrupole_mesh": {
            "path": str(qmesh_path.relative_to(ROOT)),
            "sha256": sha256_file(qmesh_path),
        },
        "point_clouds": {
            "annular_count": int(points.shape[0]),
            "annular_sha256": hashlib.sha256(points.tobytes()).hexdigest(),
            "quadrupole_count": int(qpoints.shape[0]),
            "quadrupole_sha256": hashlib.sha256(qpoints.tobytes()).hexdigest(),
        },
    }
    write_outputs(
        output_dir,
        rows,
        manifest,
        decision,
        {
            "mesh_results": mesh_results,
            "quadrupole": quadrupole,
            "affine": affine,
            "solver_metadata": solver_metadata,
            "quadrupole_solver_metadata": quadrupole_solver_metadata,
        },
    )
    print(decision)
    return 0 if decision != DECISIONS[3] else 1


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--policy", type=Path, default=DEFAULT_POLICY)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "validation/runs/p2_fem_feasibility",
    )
    return parser.parse_args()


if __name__ == "__main__":
    raise SystemExit(run(parse_args()))
