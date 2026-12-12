#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Independent scikit-fem P1/P2 tetrahedral electrostatic reference."""

from __future__ import annotations

import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Mapping

import meshio
import numpy as np
import scipy
import skfem
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from skfem import Basis, FacetBasis, LinearForm, MeshTet, asm, condense
from skfem.element import ElementTetP1, ElementTetP2
from skfem.models.poisson import laplace

EPSILON_0_F_PER_M = 8.8541878128e-12


@dataclass(frozen=True)
class GmshTetMesh:
    path: Path
    nodes: np.ndarray
    tets: np.ndarray
    triangles: np.ndarray
    triangle_tags: np.ndarray
    volume_tags: np.ndarray
    field_data: dict[str, tuple[int, int]]

    def skfem_mesh(self) -> MeshTet:
        return MeshTet(
            np.ascontiguousarray(self.nodes.T),
            np.ascontiguousarray(self.tets.T),
        )


@dataclass(frozen=True)
class FemSolution:
    order: int
    mesh: GmshTetMesh
    skmesh: MeshTet
    basis: Basis
    values: np.ndarray
    metadata: dict[str, object]


def load_gmsh_tet_mesh(path: Path) -> GmshTetMesh:
    source = meshio.read(path)
    triangles: list[np.ndarray] = []
    triangle_tags: list[np.ndarray] = []
    tets: list[np.ndarray] = []
    volume_tags: list[np.ndarray] = []
    physical = source.cell_data.get("gmsh:physical")
    if physical is None:
        raise ValueError(f"{path}: missing gmsh:physical cell data")
    for block_index, block in enumerate(source.cells):
        tags = np.asarray(physical[block_index], dtype=np.int64)
        if block.type == "triangle":
            triangles.append(np.asarray(block.data[:, :3], dtype=np.int64))
            triangle_tags.append(tags)
        elif block.type == "tetra":
            tets.append(np.asarray(block.data[:, :4], dtype=np.int64))
            volume_tags.append(tags)
    if not tets or not triangles:
        raise ValueError(f"{path}: tetrahedra and boundary triangles are required")
    fields = {
        name: (int(value[0]), int(value[1]))
        for name, value in source.field_data.items()
    }
    return GmshTetMesh(
        path=path,
        nodes=np.asarray(source.points[:, :3], dtype=float),
        tets=np.vstack(tets),
        triangles=np.vstack(triangles),
        triangle_tags=np.concatenate(triangle_tags),
        volume_tags=np.concatenate(volume_tags),
        field_data=fields,
    )


def _boundary_facets(mesh: GmshTetMesh, skmesh: MeshTet, physical_name: str) -> np.ndarray:
    if physical_name not in mesh.field_data:
        raise ValueError(f"{mesh.path}: missing physical group {physical_name!r}")
    tag, dimension = mesh.field_data[physical_name]
    if dimension != 2:
        raise ValueError(f"{mesh.path}: {physical_name!r} is not a surface group")
    selected = mesh.triangles[mesh.triangle_tags == tag]
    if selected.size == 0:
        raise ValueError(f"{mesh.path}: surface group {physical_name!r} is empty")
    facet_lookup = {
        tuple(sorted(int(value) for value in skmesh.facets[:, index])): index
        for index in range(skmesh.facets.shape[1])
    }
    try:
        return np.asarray(
            [facet_lookup[tuple(sorted(int(value) for value in triangle))] for triangle in selected],
            dtype=np.int64,
        )
    except KeyError as error:
        raise ValueError(
            f"{mesh.path}: boundary triangle {error.args[0]} is not a facet of the original tetrahedra"
        ) from error


def _peak_rss_mib() -> float:
    """Peak resident memory of this process, in MiB."""
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        class ProcessMemoryCounters(ctypes.Structure):
            _fields_ = [
                ("cb", wintypes.DWORD),
                ("PageFaultCount", wintypes.DWORD),
                ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t),
            ]

        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        current_process = kernel32.GetCurrentProcess
        current_process.argtypes = []
        current_process.restype = wintypes.HANDLE
        memory_info = kernel32.K32GetProcessMemoryInfo
        memory_info.argtypes = [
            wintypes.HANDLE, ctypes.POINTER(ProcessMemoryCounters), wintypes.DWORD
        ]
        memory_info.restype = wintypes.BOOL
        counters = ProcessMemoryCounters()
        counters.cb = ctypes.sizeof(counters)
        if not memory_info(current_process(), ctypes.byref(counters), counters.cb):
            raise ctypes.WinError(ctypes.get_last_error())
        if counters.PeakWorkingSetSize == 0:
            raise OSError("K32GetProcessMemoryInfo returned a zero peak working set")
        return float(counters.PeakWorkingSetSize) / (1024.0 * 1024.0)

    import resource

    value = float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return value / (1024.0 * 1024.0 if sys.platform == "darwin" else 1024.0)


def solve_dirichlet_laplace(
    mesh: GmshTetMesh,
    order: int,
    boundary_values: Mapping[str, float | Callable[[np.ndarray], np.ndarray]],
) -> FemSolution:
    if order not in (1, 2):
        raise ValueError("only P1 and P2 tetrahedral elements are supported")
    skmesh = mesh.skfem_mesh()
    element = ElementTetP1() if order == 1 else ElementTetP2()
    basis = Basis(skmesh, element)
    stiffness = asm(laplace, basis)
    prescribed = np.zeros(basis.N, dtype=float)
    assigned: dict[int, float] = {}
    for name, boundary_value in boundary_values.items():
        facets = _boundary_facets(mesh, skmesh, name)
        boundary_dofs = basis.get_dofs(facets=facets).all()
        if callable(boundary_value):
            voltages = np.asarray(boundary_value(basis.doflocs[:, boundary_dofs]), dtype=float)
            if voltages.shape != boundary_dofs.shape:
                raise ValueError(f"{name}: boundary callable returned the wrong shape")
        else:
            voltages = np.full(boundary_dofs.shape, float(boundary_value))
        for dof, voltage in zip(boundary_dofs, voltages):
            previous = assigned.get(int(dof))
            if previous is not None and not math.isclose(previous, float(voltage), abs_tol=1e-14):
                raise ValueError(f"conflicting Dirichlet values at DOF {dof}: {previous} and {voltage}")
            assigned[int(dof)] = float(voltage)
            prescribed[int(dof)] = float(voltage)
    if not assigned:
        raise ValueError("at least one Dirichlet boundary is required")
    dirichlet = np.asarray(sorted(assigned), dtype=np.int64)
    rhs = np.zeros(basis.N, dtype=float)
    reduced_matrix, reduced_rhs, expanded, free = condense(
        stiffness, rhs, x=prescribed, D=dirichlet
    )
    started = time.perf_counter()
    expanded[free] = spsolve(reduced_matrix, reduced_rhs)
    solve_seconds = time.perf_counter() - started
    residual = stiffness @ expanded
    residual[dirichlet] = 0.0
    denominator = max(float(np.linalg.norm(stiffness @ expanded)), 1.0)
    metadata: dict[str, object] = {
        "order": order,
        "matrix_size": [int(stiffness.shape[0]), int(stiffness.shape[1])],
        "reduced_matrix_size": [int(reduced_matrix.shape[0]), int(reduced_matrix.shape[1])],
        "dofs": int(basis.N),
        "dirichlet_dofs": int(dirichlet.size),
        "nonzero_count": int(stiffness.nnz),
        "reduced_nonzero_count": int(reduced_matrix.nnz),
        "solver": "scipy.sparse.linalg.spsolve",
        "residual_norm": float(np.linalg.norm(residual)),
        "relative_residual_norm": float(np.linalg.norm(residual) / denominator),
        "solve_seconds": solve_seconds,
        "peak_rss_mib": _peak_rss_mib(),
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "scikit_fem_version": skfem.__version__,
        "meshio_version": meshio.__version__,
    }
    return FemSolution(order, mesh, skmesh, basis, expanded, metadata)


def solve_electrostatic(
    mesh: GmshTetMesh,
    order: int,
    dirichlet_values: Mapping[str, float | Callable[[np.ndarray], np.ndarray]],
    neumann_values: Mapping[str, float] | None = None,
    floating_charges_C: Mapping[str, float] | None = None,
) -> FemSolution:
    """Independently assemble mixed and equipotential P1/P2 electrostatics."""
    if order not in (1, 2):
        raise ValueError("only P1 and P2 tetrahedral elements are supported")
    skmesh = mesh.skfem_mesh()
    element = ElementTetP1() if order == 1 else ElementTetP2()
    basis = Basis(skmesh, element)
    stiffness = asm(laplace, basis).tocsr()
    full_rhs = np.zeros(basis.N, dtype=float)

    for name, derivative in (neumann_values or {}).items():
        value = float(derivative)
        if not math.isfinite(value):
            raise ValueError(f"{name}: Neumann derivative must be finite")

        @LinearForm
        def boundary_load(test, _w, coefficient: float = value):
            return coefficient * test

        facets = _boundary_facets(mesh, skmesh, name)
        full_rhs += asm(
            boundary_load,
            FacetBasis(skmesh, element, facets=facets),
        )

    prescribed = np.zeros(basis.N, dtype=float)
    assigned: dict[int, float] = {}
    for name, boundary_value in dirichlet_values.items():
        facets = _boundary_facets(mesh, skmesh, name)
        boundary_dofs = basis.get_dofs(facets=facets).all()
        if callable(boundary_value):
            voltages = np.asarray(boundary_value(basis.doflocs[:, boundary_dofs]), dtype=float)
            if voltages.shape != boundary_dofs.shape:
                raise ValueError(f"{name}: boundary callable returned the wrong shape")
        else:
            voltages = np.full(boundary_dofs.shape, float(boundary_value))
        if not np.all(np.isfinite(voltages)):
            raise ValueError(f"{name}: Dirichlet values must be finite")
        for dof, voltage in zip(boundary_dofs, voltages):
            previous = assigned.get(int(dof))
            if previous is not None and not math.isclose(previous, float(voltage), abs_tol=1e-14):
                raise ValueError(f"conflicting Dirichlet values at DOF {dof}: {previous} and {voltage}")
            assigned[int(dof)] = float(voltage)
            prescribed[int(dof)] = float(voltage)
    if not assigned:
        raise ValueError("at least one Dirichlet boundary is required")

    floating_dofs: list[np.ndarray] = []
    floating_charges: list[float] = []
    floating_owner = np.full(basis.N, -1, dtype=np.int64)
    for name, charge in (floating_charges_C or {}).items():
        value = float(charge)
        if not math.isfinite(value):
            raise ValueError(f"{name}: floating charge must be finite")
        facets = _boundary_facets(mesh, skmesh, name)
        dofs = np.unique(basis.get_dofs(facets=facets).all())
        if dofs.size == 0:
            raise ValueError(f"{name}: floating boundary has no DOFs")
        if any(int(dof) in assigned for dof in dofs):
            raise ValueError(f"{name}: floating and Dirichlet boundaries overlap")
        if np.any(floating_owner[dofs] >= 0):
            raise ValueError(f"{name}: floating boundaries overlap")
        floating_owner[dofs] = len(floating_dofs)
        floating_dofs.append(dofs)
        floating_charges.append(value)

    fixed = np.asarray(sorted(assigned), dtype=np.int64)
    reduced_column = np.full(basis.N, -1, dtype=np.int64)
    column = 0
    for group, dofs in enumerate(floating_dofs):
        reduced_column[dofs] = column
        column += 1
    for dof in range(basis.N):
        if dof not in assigned and floating_owner[dof] < 0:
            reduced_column[dof] = column
            column += 1
    free = np.flatnonzero(reduced_column >= 0)
    transform = coo_matrix(
        (
            np.ones(free.size, dtype=float),
            (free, reduced_column[free]),
        ),
        shape=(basis.N, column),
    ).tocsr()
    reduced_matrix = (transform.T @ stiffness @ transform).tocsr()
    reduced_rhs = np.asarray(
        transform.T @ (full_rhs - stiffness @ prescribed)
    ).reshape(-1)
    charge_rhs = np.zeros(column, dtype=float)
    for group, charge in enumerate(floating_charges):
        charge_rhs[group] = charge / EPSILON_0_F_PER_M
    reduced_rhs += charge_rhs

    started = time.perf_counter()
    reduced_values = spsolve(reduced_matrix, reduced_rhs)
    solve_seconds = time.perf_counter() - started
    values = prescribed + np.asarray(transform @ reduced_values).reshape(-1)
    transformed_residual = np.asarray(
        transform.T @ (stiffness @ values - full_rhs)
    ).reshape(-1) - charge_rhs
    denominator = max(
        float(np.linalg.norm(np.asarray(transform.T @ (stiffness @ values)).reshape(-1))),
        1.0,
    )
    metadata: dict[str, object] = {
        "order": order,
        "matrix_size": [int(stiffness.shape[0]), int(stiffness.shape[1])],
        "reduced_matrix_size": [int(reduced_matrix.shape[0]), int(reduced_matrix.shape[1])],
        "dofs": int(basis.N),
        "dirichlet_dofs": int(fixed.size),
        "floating_conductors": len(floating_dofs),
        "floating_dofs": [int(dofs.size) for dofs in floating_dofs],
        "floating_charge_C": floating_charges,
        "nonzero_count": int(stiffness.nnz),
        "reduced_nonzero_count": int(reduced_matrix.nnz),
        "solver": "scipy.sparse.linalg.spsolve",
        "constraint_formulation": "explicit sparse full-to-reduced transformation",
        "residual_norm": float(np.linalg.norm(transformed_residual)),
        "relative_residual_norm": float(np.linalg.norm(transformed_residual) / denominator),
        "solve_seconds": solve_seconds,
        "peak_rss_mib": _peak_rss_mib(),
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "scikit_fem_version": skfem.__version__,
        "meshio_version": meshio.__version__,
    }
    return FemSolution(order, mesh, skmesh, basis, values, metadata)


def barycentric_coordinates(
    points: np.ndarray,
    nodes: np.ndarray,
    tets: np.ndarray,
    tet_indices: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    coordinates = nodes[tets[tet_indices]]
    transforms = np.transpose(coordinates[:, 1:] - coordinates[:, :1], (0, 2, 1))
    tails = np.linalg.solve(transforms, (points - coordinates[:, 0])[..., None])[..., 0]
    barycentric = np.column_stack([1.0 - np.sum(tails, axis=1), tails])
    gradients = np.empty((points.shape[0], 4, 3), dtype=float)
    gradients[:, 1:, :] = np.linalg.inv(transforms)
    gradients[:, 0, :] = -np.sum(gradients[:, 1:, :], axis=1)
    return barycentric, gradients


def _p2_local_entities(solution: FemSolution, tet_index: int = 0) -> list[tuple[int, ...]]:
    tet = solution.mesh.tets[tet_index]
    vertices = solution.mesh.nodes[tet]
    dofs = solution.basis.element_dofs[:, tet_index]
    locations = solution.basis.doflocs[:, dofs].T
    scale = max(float(np.max(np.linalg.norm(vertices, axis=1))), 1.0)
    tolerance = 1e-10 * scale
    entities: list[tuple[int, ...]] = []
    for location in locations:
        vertex_distance = np.linalg.norm(vertices - location, axis=1)
        if float(np.min(vertex_distance)) <= tolerance:
            entities.append((int(np.argmin(vertex_distance)),))
            continue
        matches = [
            (i, j)
            for i in range(4)
            for j in range(i + 1, 4)
            if np.linalg.norm(0.5 * (vertices[i] + vertices[j]) - location) <= tolerance
        ]
        if len(matches) != 1:
            raise ValueError("could not identify a P2 local edge DOF")
        entities.append(matches[0])
    return entities


def evaluate_solution(
    solution: FemSolution,
    points_xyz: np.ndarray,
    tolerance: float = 1e-9,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    points = np.asarray(points_xyz, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or not np.all(np.isfinite(points)):
        raise ValueError("points_xyz must be a finite array with shape (N, 3)")
    finder = solution.skmesh.element_finder()
    try:
        tet_indices = np.asarray(finder(*points.T), dtype=np.int64)
    except ValueError as error:
        raise ValueError("one or more evaluation points are outside the tetrahedral mesh") from error
    barycentric, gradients = barycentric_coordinates(
        points, solution.mesh.nodes, solution.mesh.tets, tet_indices
    )
    if np.any(barycentric < -tolerance) or np.any(barycentric > 1.0 + tolerance):
        raise ValueError("element finder returned a tetrahedron that does not contain the point")
    element_dofs = solution.basis.element_dofs[:, tet_indices].T
    local_values = solution.values[element_dofs]
    if solution.order == 1:
        phi = np.sum(barycentric * local_values, axis=1)
        gradient = np.einsum("ni,nij->nj", local_values, gradients)
        return phi, -gradient, tet_indices

    entities = _p2_local_entities(solution)
    shape = np.empty((points.shape[0], 10), dtype=float)
    shape_gradient = np.empty((points.shape[0], 10, 3), dtype=float)
    for local, entity in enumerate(entities):
        if len(entity) == 1:
            i = entity[0]
            shape[:, local] = barycentric[:, i] * (2.0 * barycentric[:, i] - 1.0)
            shape_gradient[:, local] = (
                (4.0 * barycentric[:, i] - 1.0)[:, None] * gradients[:, i]
            )
        else:
            i, j = entity
            shape[:, local] = 4.0 * barycentric[:, i] * barycentric[:, j]
            shape_gradient[:, local] = 4.0 * (
                barycentric[:, i, None] * gradients[:, j]
                + barycentric[:, j, None] * gradients[:, i]
            )
    phi = np.sum(shape * local_values, axis=1)
    gradient = np.einsum("ni,nij->nj", local_values, shape_gradient)
    return phi, -gradient, tet_indices
