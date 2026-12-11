# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

import json
import subprocess
import sys
from argparse import Namespace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from physical_validation import EPSILON0, spherical_capacitor_solution
from run_spherical_capacitor import (
    DEFAULT_POLICY,
    ROOT,
    latitude_pairs,
    make_config,
    node_samples,
    run,
    sample_metrics,
    sphere_quadrature,
    verify_spherical_mesh,
)


def test_spherical_solution_boundaries_and_voltage_offset():
    points = np.array([[1., 0, 0], [0, 0, 2.]])
    phi, electric = spherical_capacitor_solution(points, 1, 2, 3, -2)
    np.testing.assert_allclose(phi, [3, -2])
    np.testing.assert_allclose(electric, [[10, 0, 0], [0, 0, 2.5]])
    shifted_phi, shifted_e = spherical_capacitor_solution(points, 1, 2, 10, 5)
    np.testing.assert_allclose(shifted_phi, phi + 7)
    np.testing.assert_allclose(shifted_e, electric)


@pytest.mark.parametrize("a,b,points", [
    (0, 2, [[1, 0, 0]]), (2, 1, [[1, 0, 0]]),
    (1, np.inf, [[1, 0, 0]]), (1, 2, [[0, 0, 0]]),
    (1, 2, [[3, 0, 0]]), (1, 2, [[np.nan, 0, 0]]), (1, 2, []),
])
def test_spherical_solution_rejects_invalid_domain(a, b, points):
    with pytest.raises(ValueError):
        spherical_capacitor_solution(np.array(points), a, b, 1, 0)


def test_spherical_solution_is_negative_potential_gradient():
    point = np.array([[0.8, -1., 0.7]])
    _, electric = spherical_capacitor_solution(point, 1, 2, -3, 2)
    for dim in range(3):
        shift = np.zeros_like(point)
        shift[0, dim] = 1e-6
        plus, _ = spherical_capacitor_solution(point + shift, 1, 2, -3, 2)
        minus, _ = spherical_capacitor_solution(point - shift, 1, 2, -3, 2)
        assert -(plus[0] - minus[0]) / 2e-6 == pytest.approx(electric[0, dim], rel=1e-8)


@pytest.mark.parametrize("vin,vout", [(1, 0), (-1, 0), (7, 6)])
def test_sphere_quadrature_and_analytic_flux(vin, vout):
    directions, weights = sphere_quadrature(10, 20)
    assert np.sum(weights) == pytest.approx(4*np.pi)
    np.testing.assert_allclose(np.linalg.norm(directions, axis=1), 1)
    np.testing.assert_allclose(np.sum(weights[:, None]*directions, axis=0), 0, atol=1e-14)
    for radius in (1.25, 1.5, 1.75):
        points = directions * radius
        phi, electric = spherical_capacitor_solution(points, 1, 2, vin, vout)
        metrics = sample_metrics(points, weights, phi, electric, 1, 2, vin, vout)
        assert metrics["E_rel_L2"] == 0
        assert metrics["phi_voltage_nLinf"] == 0
        assert metrics["charge_rel_error_max"] < 1e-14
        assert metrics["capacitance_F"] == pytest.approx(8*np.pi*EPSILON0)
        # The gate must reject a sign or scaling error rather than renormalizing it away.
        wrong = sample_metrics(points, weights, phi, -electric, 1, 2, vin, vout)
        assert wrong["E_rel_L2"] == pytest.approx(2)
        assert wrong["charge_rel_error_max"] == pytest.approx(2)


def test_spherical_config_preserves_policy_and_node_alignment(tmp_path):
    policy = json.loads(DEFAULT_POLICY.read_text())
    directions, _ = sphere_quadrature(policy["angular_mu_count"], policy["angular_phi_count"])
    config = make_config(tmp_path / "geometry.json", tmp_path, 2, [0.015], directions, 1, 0)
    fs = config["fieldsolver"]
    assert fs["element_order"] == 2
    assert [b["target"] for b in fs["boundaries"]] == ["inner", "outer"]
    bands = latitude_pairs(directions)
    np.testing.assert_array_equal(np.sort(np.concatenate(bands)), np.arange(len(directions)))
    for output, indices in zip(fs["outputs"], bands):
        for dim, name in enumerate(("x_m", "y_m", "z_m")):
            axis = np.asarray(output["grid"][name])
            assert len(axis) >= 2 and np.all(np.diff(axis) > 0)
            assert np.max(np.min(abs(axis[:, None] - 0.015*directions[indices, dim]), axis=0)) < 1e-12
    assert (ROOT / policy["geometry_spec"]).exists()


def test_spherical_geometry_builder_labels_inner_outer_surfaces(tmp_path):
    pytest.importorskip("gmsh")
    pytest.importorskip("meshio")
    spec = ROOT / "examples/fieldsolver/geometry_build/spherical_capacitor_occ.json"
    mesh = tmp_path / "sphere.msh"
    result = subprocess.run([sys.executable, str(ROOT / "tools/fieldsolver_geometry_build.py"),
                             str(spec), "--mesh-output", str(mesh), "--geometry-output",
                             str(tmp_path / "geometry.json")], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    stats = verify_spherical_mesh(mesh, .01, .02)
    assert stats["mesh_tetrahedra"] > 0
    # This checks faceting is reported, not an accuracy gate on the coarse mesh.
    assert 0 < stats["inner_surface_centroid_radial_deficit_rel_max"] < 1
    with pytest.raises(ValueError, match="vertices"):
        verify_spherical_mesh(mesh, .02, .01)


@pytest.mark.parametrize("n_mu,n_phi", [(1, 20), (3, 20), (10, 3)])
def test_invalid_quadrature_rejected(n_mu, n_phi):
    with pytest.raises(ValueError):
        sphere_quadrature(n_mu, n_phi)


def test_metric_rejects_nonfinite_and_incomplete_quadrature():
    directions, weights = sphere_quadrature(4, 8)
    points = directions * 1.5
    phi, electric = spherical_capacitor_solution(points, 1, 2, 1, 0)
    with pytest.raises(ValueError, match="4pi"):
        sample_metrics(points, weights/2, phi, electric, 1, 2, 1, 0)
    electric[0, 0] = np.nan
    with pytest.raises(ValueError, match="non-finite"):
        sample_metrics(points, weights, phi, electric, 1, 2, 1, 0)


def test_node_sampler_does_not_interpolate_or_accept_invalid_nodes(monkeypatch):
    import run_spherical_capacitor as runner
    values = np.arange(8., dtype=float).reshape((2, 2, 2))
    mask = np.ones((2, 2, 2), dtype=int)
    field = SimpleNamespace(x=np.array([0., 1.]), y=np.array([0., 1.]), z=np.array([0., 1.]),
                            ex=values, ey=values, ez=values, phi=values, valid_mask=mask)
    monkeypatch.setattr(runner, "load_field_array_v1_strict", lambda *args, **kwargs: field)
    phi, _ = node_samples(Path("unused.h5"), np.array([[0., 1., 0.]]))
    assert phi[0] == 2
    with pytest.raises(ValueError, match="not output-grid nodes"):
        node_samples(Path("unused.h5"), np.array([[.5, 1., 0.]]))
    mask[0, 1, 0] = 0
    with pytest.raises(ValueError, match="invalid FEM"):
        node_samples(Path("unused.h5"), np.array([[0., 1., 0.]]))


def test_runner_reports_missing_solver_and_preserves_existing_evidence(tmp_path):
    output = tmp_path / "evidence"
    args = Namespace(output_dir=output, policy=DEFAULT_POLICY,
                     fieldsolver=tmp_path / "missing-solver", builder=tmp_path / "missing-builder", timeout_s=10)
    assert run(args) == 1
    summary = (output / "summary.json").read_text()
    assert json.loads(summary)["status"] == "FAIL"
    with pytest.raises(FileExistsError):
        run(args)
    assert (output / "summary.json").read_text() == summary
