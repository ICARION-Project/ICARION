#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Offline native-artifact diagnostics. Never a replacement for release acceptance."""
from __future__ import annotations

import argparse
import json
import math
import subprocess
from pathlib import Path

import gmsh
import numpy as np


def main() -> None:
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--fieldsolver", type=Path, required=True)
    parser.add_argument("--probe", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    rows = []
    for level, size in enumerate((0.008, 0.005, 0.003)):
        case = out / f"level_{level}"
        case.mkdir()
        gmsh.initialize()
        try:
            gmsh.option.setNumber("General.NumThreads", 1)
            gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
            gmsh.option.setNumber("Mesh.MeshSizeMin", size)
            gmsh.option.setNumber("Mesh.MeshSizeMax", size)
            gmsh.model.add("native_spherical_capacitor")
            outer = gmsh.model.occ.addSphere(0, 0, 0, 0.02)
            inner = gmsh.model.occ.addSphere(0, 0, 0, 0.01)
            volume, _ = gmsh.model.occ.cut([(3, outer)], [(3, inner)])
            gmsh.model.occ.synchronize()
            for dim, tag in gmsh.model.getBoundary(volume, oriented=False):
                area = gmsh.model.occ.getMass(dim, tag)
                physical = 1 if abs(area - 4 * math.pi * 0.01**2) < 1e-9 else 2
                gmsh.model.addPhysicalGroup(2, [tag], physical)
                gmsh.model.setPhysicalName(2, physical, "inner" if physical == 1 else "outer")
            gmsh.model.addPhysicalGroup(3, [v[1] for v in volume], 1)
            gmsh.model.setPhysicalName(3, 1, "vacuum")
            gmsh.model.mesh.generate(3)
            gmsh.write(str(case / "shell.msh"))
        finally:
            gmsh.finalize()
        geometry = {
            "contract": "analytic_physical_mesh_intersection_v1",
            "reference_box_m": [[-0.021] * 3, [0.021] * 3],
            "maximum_conductor_deviation_m": size,
            "reference_boundary_tags": [],
            "conductors": [
                {"id": "inner", "kind": "sphere", "center_m": [0, 0, 0],
                 "radius_m": 0.01, "boundary_tags": [1]},
                {"id": "outer", "kind": "exterior_sphere", "center_m": [0, 0, 0],
                 "radius_m": 0.02, "boundary_tags": [2]},
            ],
        }
        directions = np.asarray([[1, .27, .39], [-.3, 1, .2], [.2, .3, 1],
                                 [-1, -.4, -.2], [.4, -1, .3]], dtype=float)
        directions /= np.linalg.norm(directions, axis=1)[:, None]
        points = [list(d * r) for r in (0.012, 0.015, 0.018) for d in directions]
        points += [list(directions[0] * r) for r in (0.00999, 0.01000001, 0.01999999, 0.02001)]
        request = {"points_m": points}
        (case / "points.json").write_text(json.dumps(request, indent=2) + "\n")
        for order in (1, 2):
            field = case / f"native_P{order}.h5"
            config = {"fieldsolver": {
                "backend": "fem_tet", "element_order": order,
                "geometry": {"source": "inline", "type": "imported_mesh",
                             "mesh_file": str(case / "shell.msh"),
                             "electrodes": [{"id": x, "physical_group": x} for x in ("inner", "outer")]},
                "boundaries": [{"target": "inner", "type": "dirichlet", "potential_V": 1.},
                               {"target": "outer", "type": "dirichlet", "potential_V": 0.}],
                "numerics": {"tolerance": 1e-11, "max_iterations": 20000},
                "outputs": [{"id": "native", "kind": "native_tetrahedral", "path": str(field),
                             "geometry_contract": geometry}],
            }}
            path = case / f"config_P{order}.json"
            path.write_text(json.dumps(config, indent=2) + "\n")
            with (case / f"solve_P{order}.log").open("w") as log:
                subprocess.run([str(args.fieldsolver.resolve()), "--config", str(path)],
                               stdout=log, stderr=subprocess.STDOUT, check=True)
            result = subprocess.run([str(args.probe.resolve()), str(field)],
                                    input=json.dumps(request), text=True, capture_output=True, check=True)
            (case / f"probe_P{order}.stderr").write_text(result.stderr)
            data = json.loads(result.stdout)
            (case / f"probe_P{order}.json").write_text(json.dumps(data, indent=2) + "\n")
            phi_errors, field_errors = [], []
            for sample in data["samples"][:15]:
                if sample["status"] != "ValidVacuum":
                    raise RuntimeError("Interior reference sample unsupported")
                p = np.asarray(sample["position_m"])
                r = np.linalg.norm(p)
                phi = 0.02 / r - 1
                electric = 0.02 * p / r**3
                phi_errors.append((sample["phi_V"] - phi)**2)
                field_errors.append(np.linalg.norm(np.asarray(sample["E_V_per_m"]) - electric)**2
                                    / np.linalg.norm(electric)**2)
            rows.append({"classification": "DIAGNOSTIC", "level": level, "mesh_size_m": size,
                         "order": order, "potential_rms_error_V": float(np.sqrt(np.mean(phi_errors))),
                         "field_relative_rms_error": float(np.sqrt(np.mean(field_errors))),
                         **{k: v for k, v in data.items() if k != "samples"}})
    (out / "summary.json").write_text(json.dumps(rows, indent=2) + "\n")
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
