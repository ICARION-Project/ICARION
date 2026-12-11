# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

import sys
from pathlib import Path

import meshio
import numpy as np

FIELD_SOLVER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(FIELD_SOLVER_DIR))

from p2_fem_reference import (  # noqa: E402
    FemSolution,
    evaluate_solution,
    load_gmsh_tet_mesh,
    solve_dirichlet_laplace,
    solve_electrostatic,
)
from run_p2_fem_study import classify  # noqa: E402


def write_unit_cube(path: Path) -> None:
    points = np.asarray(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    triangles = np.asarray([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    meshio.write(
        path,
        meshio.Mesh(
            points,
            [("triangle", triangles), ("tetra", np.asarray([[0, 1, 2, 3]]))],
            cell_data={
                "gmsh:physical": [np.ones(4, dtype=int), np.ones(1, dtype=int)],
                "gmsh:geometrical": [np.ones(4, dtype=int), np.ones(1, dtype=int)],
            },
            field_data={"boundary": np.asarray([1, 2]), "volume": np.asarray([1, 3])},
        ),
        file_format="gmsh22",
    )


def write_grouped_cube(path: Path) -> None:
    points = np.asarray(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ]
    )
    tets = np.asarray(
        [
            [0, 1, 2, 6],
            [0, 2, 3, 6],
            [0, 3, 7, 6],
            [0, 7, 4, 6],
            [0, 4, 5, 6],
            [0, 5, 1, 6],
        ]
    )
    face_counts: dict[tuple[int, int, int], int] = {}
    for tet in tets:
        for face in (
            (tet[0], tet[1], tet[2]),
            (tet[0], tet[1], tet[3]),
            (tet[0], tet[2], tet[3]),
            (tet[1], tet[2], tet[3]),
        ):
            key = tuple(sorted(int(node) for node in face))
            face_counts[key] = face_counts.get(key, 0) + 1
    triangles = np.asarray([face for face, count in face_counts.items() if count == 1])
    tags = np.asarray(
        [
            1 if np.allclose(points[face, 2], 0.0)
            else 2 if np.allclose(points[face, 2], 1.0)
            else 3
            for face in triangles
        ],
        dtype=int,
    )
    meshio.write(
        path,
        meshio.Mesh(
            points,
            [("triangle", triangles), ("tetra", tets)],
            cell_data={
                "gmsh:physical": [tags, np.full(tets.shape[0], 4, dtype=int)],
                "gmsh:geometrical": [tags, np.full(tets.shape[0], 4, dtype=int)],
            },
            field_data={
                "bottom": np.asarray([1, 2]),
                "top": np.asarray([2, 2]),
                "sides": np.asarray([3, 2]),
                "volume": np.asarray([4, 3]),
            },
        ),
        file_format="gmsh22",
    )


def test_affine_p1_and_p2_solve_to_roundoff(tmp_path: Path) -> None:
    path = tmp_path / "unit.msh"
    write_unit_cube(path)
    mesh = load_gmsh_tet_mesh(path)
    points = np.asarray([[0.1, 0.2, 0.3], [0.2, 0.1, 0.15]])
    for order in (1, 2):
        solution = solve_dirichlet_laplace(mesh, order, {"boundary": 0.0})
        affine = 1.0 + 2.0 * solution.basis.doflocs[0] - 3.0 * solution.basis.doflocs[1] + 4.0 * solution.basis.doflocs[2]
        solution = FemSolution(order, mesh, solution.skmesh, solution.basis, affine, solution.metadata)
        phi, electric, indices = evaluate_solution(solution, points)
        assert np.max(np.abs(phi - (1.0 + 2.0 * points[:, 0] - 3.0 * points[:, 1] + 4.0 * points[:, 2]))) < 1e-12
        assert np.max(np.abs(electric - np.asarray([-2.0, 3.0, -4.0]))) < 1e-12
        assert np.array_equal(indices, np.zeros(points.shape[0], dtype=int))


def test_p2_evaluator_reproduces_quadratic_potential_and_gradient(tmp_path: Path) -> None:
    path = tmp_path / "unit.msh"
    write_unit_cube(path)
    mesh = load_gmsh_tet_mesh(path)
    solution = solve_dirichlet_laplace(mesh, 2, {"boundary": 0.0})
    x, y, z = solution.basis.doflocs
    values = 1.0 + x*x + 2.0*y*y - z*z + x*y + 0.5*x*z
    solution = FemSolution(2, mesh, solution.skmesh, solution.basis, values, solution.metadata)
    points = np.asarray([[0.1, 0.2, 0.3], [0.35, 0.2, 0.1]])
    phi, electric, _ = evaluate_solution(solution, points)
    expected_phi = 1.0 + points[:, 0]**2 + 2.0*points[:, 1]**2 - points[:, 2]**2 + points[:, 0]*points[:, 1] + 0.5*points[:, 0]*points[:, 2]
    gradient = np.column_stack([
        2.0*points[:, 0] + points[:, 1] + 0.5*points[:, 2],
        4.0*points[:, 1] + points[:, 0],
        -2.0*points[:, 2] + 0.5*points[:, 0],
    ])
    assert np.max(np.abs(phi - expected_phi)) < 1e-12
    assert np.max(np.abs(electric + gradient)) < 1e-12


def test_p2_dirichlet_assignment_includes_edge_dofs(tmp_path: Path) -> None:
    path = tmp_path / "unit.msh"
    write_unit_cube(path)
    solution = solve_dirichlet_laplace(
        load_gmsh_tet_mesh(path), 2, {"boundary": 2.5}
    )
    assert solution.metadata["dofs"] == 10
    assert solution.metadata["dirichlet_dofs"] == 10
    assert np.allclose(solution.values, 2.5)


def test_p2_independent_nonzero_neumann_is_affine(tmp_path: Path) -> None:
    path = tmp_path / "grouped_cube.msh"
    write_grouped_cube(path)
    mesh = load_gmsh_tet_mesh(path)
    solution = solve_electrostatic(
        mesh,
        2,
        {"bottom": 0.0},
        neumann_values={"top": 2.5},
    )
    points = np.asarray([[0.17, 0.23, 0.31], [0.71, 0.19, 0.83]])
    phi, electric, _ = evaluate_solution(solution, points)
    assert np.max(np.abs(phi - 2.5 * points[:, 2])) < 1e-11
    assert np.max(np.abs(electric - np.asarray([0.0, 0.0, -2.5]))) < 1e-11
    assert solution.metadata["floating_conductors"] == 0
    assert solution.metadata["relative_residual_norm"] < 1e-12


def test_p2_independent_floating_charge_and_sign_reversal(tmp_path: Path) -> None:
    path = tmp_path / "grouped_cube.msh"
    write_grouped_cube(path)
    mesh = load_gmsh_tet_mesh(path)
    epsilon_0 = 8.8541878128e-12
    points = np.asarray([[0.17, 0.23, 0.31], [0.71, 0.19, 0.83]])
    fields = []
    for voltage in (0.0, 0.75, -0.75):
        solution = solve_electrostatic(
            mesh,
            2,
            {"bottom": 0.0},
            floating_charges_C={"top": epsilon_0 * voltage},
        )
        phi, electric, _ = evaluate_solution(solution, points)
        assert np.max(np.abs(phi - voltage * points[:, 2])) < 1e-11
        assert np.max(np.abs(electric - np.asarray([0.0, 0.0, -voltage]))) < 1e-11
        assert solution.metadata["floating_conductors"] == 1
        assert solution.metadata["relative_residual_norm"] < 1e-12
        fields.append((phi, electric))
    assert np.max(np.abs(fields[1][0] + fields[2][0])) < 1e-12
    assert np.max(np.abs(fields[1][1] + fields[2][1])) < 1e-12


def test_classification_gates_candidate_asymmetry_not_p1_baseline() -> None:
    common = {
        "phi_nLinf": 0.001,
        "E_rel_L2": 0.001,
        "Er_azimuthal_rel_range": 0.001,
        "Etheta_rel_max": 0.001,
        "Ez_azimuthal_abs_range": 0.001,
        "charge_rel_error_radius_1": 0.001,
        "charge_rel_error_radius_2": 0.001,
        "charge_radius_consistency": 0.001,
        "path_work_endpoint_error_V": 1e-12,
    }
    p1 = {key: value * 10.0 for key, value in common.items()}
    mesh_results = {"mesh": {"P1": p1, "P2": common}}
    quadrupole = {
        "perturbed": {
            "P1": {"asymmetry_retention_ratio": 2.0},
            "P2": {"asymmetry_retention_ratio": 1.0},
        }
    }
    policy = {
        "limits": {
            "minimum_E_rel_L2_improvement_fraction": 0.40,
            "minimum_improved_azimuthal_metric_count": 2,
            "maximum_degradation_ratio": 1.10,
            "asymmetry_retention_ratio_min": 0.90,
            "asymmetry_retention_ratio_max": 1.10,
            "target_phi_nLinf": 0.005,
            "target_E_rel_L2": 0.015,
        }
    }
    assert classify(mesh_results, quadrupole, policy) == "P2_FEM_PROMISING"
