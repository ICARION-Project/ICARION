# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

import json
import sys
from pathlib import Path

import meshio
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from elmer_reference import load_elmer_potential, sif_text, verify_converted_boundaries
from p2_fem_reference import evaluate_solution, load_gmsh_tet_mesh
from run_elmer_comparison import ROOT, case_data, elmer_boundary_values, metrics


def fixture_files(tmp_path, order, quadratic=False, corrupt=None):
    vertices = np.asarray([[0., 0, 0], [1., 0, 0], [0., 1., 0], [0., 0., 1.]])
    triangles = np.asarray([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]])
    source = tmp_path / "original.msh"
    meshio.write(source, meshio.Mesh(vertices, [("tetra", [[0, 1, 2, 3]]), ("triangle", triangles)],
        cell_data={"gmsh:physical": [np.array([1]), np.array([1, 1, 2, 2])],
                   "gmsh:geometrical": [np.array([1]), np.array([1, 1, 2, 2])]},
        field_data={"volume": [1, 3], "inner": [1, 2], "outer": [2, 2]}), file_format="gmsh22", binary=False)
    if order == 2:
        edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
        points = np.vstack([vertices, [(vertices[i]+vertices[j])/2 for i, j in edges]])
        cells = [("tetra10", [list(range(10))])]
    else:
        points, cells = vertices, [("tetra", [[0, 1, 2, 3]])]
    potential = (points[:, 0]**2 + 2*points[:, 0]*points[:, 1] - 3*points[:, 2]**2 + 1
                 if quadratic else 2*points[:, 0]-3*points[:, 1]+4*points[:, 2]+7)
    if corrupt == "coordinate":
        points[-1, 0] += .01
    if corrupt == "connectivity":
        cells[0][1][0][3] = 2
    if corrupt == "nan":
        potential[0] = np.nan
    # Deliberately renumber VTU nodes, so index-based imports would fail.
    permutation = np.arange(len(points))[::-1]
    inverse = np.argsort(permutation)
    output = tmp_path / "external.vtu"
    meshio.write(output, meshio.Mesh(points[permutation], [(name, inverse[np.asarray(data)]) for name, data in cells],
                                    point_data={"potential": potential[permutation]}))
    return source, output


@pytest.mark.parametrize("order,quadratic", [(1, False), (2, False), (2, True)])
def test_imported_potential_is_evaluated_without_resolving(tmp_path, order, quadratic):
    source, output = fixture_files(tmp_path, order, quadratic)
    solution = load_elmer_potential(source, output, order)
    points = np.asarray([[.1, .2, .3], [.3, .1, .2]])
    phi, electric, _ = evaluate_solution(solution, points)
    x, y, z = points.T
    expected_phi = x*x+2*x*y-3*z*z+1 if quadratic else 2*x-3*y+4*z+7
    expected_e = np.column_stack([-2*x-2*y, -2*x, 6*z]) if quadratic else np.tile([-2, 3, -4], (2, 1))
    np.testing.assert_allclose(phi, expected_phi, atol=1e-14)
    np.testing.assert_allclose(electric, expected_e, atol=1e-14)


@pytest.mark.parametrize("corrupt", ["coordinate", "connectivity", "nan"])
def test_import_rejects_corrupted_external_results(tmp_path, corrupt):
    source, output = fixture_files(tmp_path, 2, corrupt=corrupt)
    with pytest.raises(ValueError):
        load_elmer_potential(source, output, 2)


def test_import_rejects_wrong_element_order(tmp_path):
    source, output = fixture_files(tmp_path, 1)
    with pytest.raises(ValueError):
        load_elmer_potential(source, output, 2)


@pytest.mark.parametrize("kind", ["plate", "coaxial", "spherical"])
def test_analytical_surface_metrics_and_flux(kind):
    policy = json.loads((ROOT / "validation/fieldsolver/elmer_comparison_policy.json").read_text())
    _, sizes, surfaces, _ = case_data(kind, policy)
    assert len(sizes) >= 4
    for surface in surfaces:
        result = metrics(surface, surface.potential, surface.electric)
        assert result["E_rel_L2"] == 0
        assert result["phi_voltage_nLinf"] == 0
        assert result["charge_rel_error_max"] < 1e-14
        wrong = metrics(surface, surface.potential, -surface.electric)
        assert wrong["E_rel_L2"] == pytest.approx(2)
        assert wrong["charge_rel_error_max"] == pytest.approx(2)


def test_sif_keeps_boundary_labels_and_full_precision_output():
    text = sif_text({2: -.5, 7: 1.5})
    assert "Target Boundaries(1) = 2" in text
    assert "Potential = Real -0.5" in text
    assert "Target Boundaries(1) = 7" in text
    assert "Binary Output = True" in text
    assert "Single Precision = False" in text
    assert "Calculate Electric Field = False" in text


@pytest.mark.parametrize("corrupt", [None, "tag", "face"])
def test_native_boundary_conversion_preserves_physical_faces(tmp_path, corrupt):
    source, _ = fixture_files(tmp_path, 1)
    original = load_gmsh_tet_mesh(source)
    (tmp_path / "mesh.nodes").write_text("10 -1 0 0 0\n20 -1 1 0 0\n30 -1 0 1 0\n40 -1 0 0 1\n")
    lines = []
    for index, (triangle, tag) in enumerate(zip(original.triangles, original.triangle_tags), 1):
        nodes = (triangle+1)*10
        if index == 1 and corrupt == "tag":
            tag = 2
        if index == 1 and corrupt == "face":
            nodes[-1] = 40
        lines.append(f"{index} {tag} 1 0 303 {' '.join(map(str, nodes))}\n")
    (tmp_path / "mesh.boundary").write_text("".join(lines))
    if corrupt:
        with pytest.raises(ValueError):
            verify_converted_boundaries(original, tmp_path)
    else:
        assert verify_converted_boundaries(original, tmp_path)["verified_boundary_triangles"] == 4


def test_elmer_boundary_mapping_uses_manifest_not_hardcoded_tags(tmp_path):
    manifest = tmp_path / "geometry.json"
    manifest.write_text(json.dumps({"electrodes": [{"id": "inner", "physical_group": "surface"}],
        "physical_groups": [{"id": "surface", "tag": 17, "dimension": 2},
                            {"id": "vacuum", "tag": 1, "dimension": 3}]}))
    config = {"fieldsolver": {"boundaries": [{"target": "inner", "type": "dirichlet", "potential_V": -2.5}]}}
    assert elmer_boundary_values(manifest, config) == {17: -2.5}
    config["fieldsolver"]["boundaries"][0] = {"target": "inner", "type": "neumann", "normal_dphi_dn_V_per_m": 0}
    assert elmer_boundary_values(manifest, config) == {}
    config["fieldsolver"]["boundaries"][0]["normal_dphi_dn_V_per_m"] = 1
    with pytest.raises(ValueError, match="homogeneous Neumann"):
        elmer_boundary_values(manifest, config)
