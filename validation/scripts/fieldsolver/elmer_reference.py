# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Optional external Elmer solve; import nodal potential without a Python re-solve."""
from __future__ import annotations

import os
from pathlib import Path

import meshio
import numpy as np
from p2_fem_reference import FemSolution, load_gmsh_tet_mesh
from physical_validation import EPSILON0
from run_fieldsolver_physical_validation import artifact_hashes, run_command
from scipy.spatial import cKDTree
from skfem import Basis
from skfem.element import ElementTetP1, ElementTetP2


def canonical_connectivity(elements):
    elements = np.sort(elements, axis=1)
    return elements[np.lexsort(elements.T[::-1])]


def verify_converted_boundaries(original, directory: Path) -> dict[str, int]:
    """Check physical surface IDs after ElmerGrid, independently of VTU offsets."""
    nodes = np.loadtxt(directory / "mesh.nodes", ndmin=2)
    boundary = np.loadtxt(directory / "mesh.boundary", dtype=np.int64, ndmin=2)
    if not np.all(np.isin(boundary[:, 4], [303, 306])):
        raise ValueError("expected triangular Elmer boundaries")
    order = np.argsort(nodes[:, 0])
    node_ids = nodes[order, 0].astype(np.int64)
    corners = boundary[:, 5:8]
    positions = np.searchsorted(node_ids, corners)
    if np.any(positions >= len(node_ids)) or not np.array_equal(node_ids[positions], corners):
        raise ValueError("Elmer boundary refers to an unknown node")
    distance, original_ids = cKDTree(original.nodes).query(nodes[order[positions], 2:5])
    if np.max(distance) > 1e-11:
        raise ValueError("converted boundary corners moved")
    if set(boundary[:, 1]) != set(original.triangle_tags):
        raise ValueError("converted physical boundary IDs changed")
    for tag in np.unique(original.triangle_tags):
        expected = original.triangles[original.triangle_tags == tag]
        actual = original_ids[boundary[:, 1] == tag]
        if not np.array_equal(canonical_connectivity(expected), canonical_connectivity(actual)):
            raise ValueError(f"converted physical boundary {tag} changed faces")
    return {"verified_boundary_triangles": len(boundary), "verified_boundary_groups": len(np.unique(boundary[:, 1]))}


def sif_text(boundaries: dict[int, float]) -> str:
    """Natural boundaries not listed here have zero normal electric flux."""
    conditions = "\n".join(
        f"Boundary Condition {index}\n  Target Boundaries(1) = {tag}\n"
        f"  Potential = Real {voltage:.17g}\nEnd\n"
        for index, (tag, voltage) in enumerate(sorted(boundaries.items()), 1)
    )
    return f'''Check Keywords Warn
Header
  Mesh DB "." "mesh"
End
Simulation
  Max Output Level = 5
  Coordinate System = Cartesian 3D
  Simulation Type = Steady State
  Steady State Max Iterations = 1
End
Constants
  Permittivity Of Vacuum = {EPSILON0:.17g}
End
Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
End
Material 1
  Relative Permittivity = 1.0
End
Equation 1
  Active Solvers(2) = 1 2
End
Solver 1
  Equation = Electrostatics
  Variable = Potential
  Variable DOFs = 1
  Procedure = "StatElecSolve" "StatElecSolver"
  Calculate Electric Field = False
  Calculate Electric Flux = False
  Linear System Solver = Iterative
  Linear System Iterative Method = CG
  Linear System Preconditioning = ILU1
  Linear System Convergence Tolerance = 1.0e-12
  Linear System Max Iterations = 20000
  Linear System Abort Not Converged = True
  Nonlinear System Max Iterations = 1
End
Solver 2
  Exec Solver = After All
  Equation = Result Output
  Procedure = "ResultOutputSolve" "ResultOutputSolver"
  Output File Name = "result"
  Vtu Format = True
  Binary Output = True
  Single Precision = False
  Save Geometry Ids = True
End
{conditions}'''


def load_elmer_potential(mesh_path: Path, vtu_path: Path, order: int) -> FemSolution:
    """Match Elmer nodal values to reference DOFs; never assemble/solve a matrix."""
    if order not in (1, 2):
        raise ValueError("Elmer comparison supports P1/P2 only")
    original = load_gmsh_tet_mesh(mesh_path)
    output = meshio.read(vtu_path)
    names = [name for name in output.point_data if name.lower() == "potential"]
    if len(names) != 1:
        raise ValueError("Elmer VTU must contain one nodal Potential field")
    potential = np.asarray(output.point_data[names[0]], dtype=float).reshape(-1)
    if potential.shape != (len(output.points),) or not np.isfinite(potential).all():
        raise ValueError("Elmer potential is non-finite or has an invalid shape")
    skmesh = original.skfem_mesh()
    # Only topology/DOF locations are used; no assembly or quadrature-based solve.
    basis = Basis(skmesh, ElementTetP1() if order == 1 else ElementTetP2(), intorder=0)
    distances, indices = cKDTree(output.points[:, :3]).query(basis.doflocs.T)
    max_dof_distance = float(np.max(distances))
    if np.max(distances) > 1e-11 or len(np.unique(indices)) != len(indices):
        raise ValueError("Elmer geometry/DOFs differ from the original straight-sided mesh")
    cell_type = "tetra" if order == 1 else "tetra10"
    if cell_type not in output.cells_dict:
        raise ValueError("Elmer output has the wrong tetrahedral element order")
    cells = output.cells_dict[cell_type]
    distances, vertex_ids = cKDTree(original.nodes).query(output.points[cells[:, :4]])
    if np.max(distances) > 1e-11:
        raise ValueError("Elmer tetrahedron corners differ from the source mesh")
    if not np.array_equal(canonical_connectivity(vertex_ids), canonical_connectivity(original.tets)):
        raise ValueError("Elmer changed tetrahedral connectivity")
    return FemSolution(order, original, skmesh, basis, potential[indices], {
        "solver": "Elmer StatElecSolver", "evaluation": "gradient of imported nodal potential",
        "potential_dofs": len(indices), "max_coordinate_match_m": max_dof_distance,
    })


def solve_elmer(mesh: Path, directory: Path, order: int, boundaries: dict[int, float],
                elmergrid: Path, elmersolver: Path, timeout_s: float = 600,
                module_dir: Path | None = None):
    directory.mkdir(parents=True, exist_ok=False)
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    if module_dir is not None:
        env["ELMER_LIB"] = str(module_dir.resolve())
    command = [str(elmergrid.resolve()), "14", "2", str(mesh.resolve()), "-out", "mesh"]
    if order == 2:
        command.append("-increase")
    for name, argv in (("convert", command), ("solve", [str(elmersolver.resolve()), "case.sif"])):
        if name == "solve":
            (directory / "case.sif").write_text(sif_text(boundaries), encoding="utf-8")
        result = run_command(argv, directory, directory / f"{name}.stdout.log",
                             directory / f"{name}.stderr.log", timeout_s, env)
        if result.returncode or result.timed_out:
            raise RuntimeError(f"Elmer {name} failed (code {result.returncode}, timeout={result.timed_out}); see {directory}")
    if "Elmer Solver: ALL DONE" not in (directory / "solve.stdout.log").read_text():
        raise RuntimeError("Elmer did not report successful completion (exit code alone is insufficient)")
    outputs = list((directory / "mesh").glob("result*.vtu"))
    if len(outputs) != 1:
        raise ValueError(f"expected one Elmer VTU, found {outputs}")
    solution = load_elmer_potential(mesh, outputs[0], order)
    solution.metadata.update(verify_converted_boundaries(solution.mesh, directory / "mesh"))
    solution.metadata["artifacts"] = artifact_hashes({
        "ElmerGrid": elmergrid, "ElmerSolver": elmersolver,
        "ElmerCoreAdjacentToExecutable": elmersolver.resolve().parent / "libelmersolver.so",
        "sif": directory / "case.sif", "vtu": outputs[0],
        "conversion_log": directory / "convert.stdout.log", "solver_log": directory / "solve.stdout.log",
        **({name: module_dir / name for name in ("StatElecSolve.so", "ResultOutputSolve.so")}
           if module_dir is not None else {}),
        **{p.name: p for p in (directory / "mesh").glob("mesh.*")},
    })
    return solution
