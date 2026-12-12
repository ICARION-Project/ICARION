# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

import csv
import json
import math
import os
import stat
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pytest

FIELD_SOLVER_DIR = Path(__file__).resolve().parents[1]
ROOT = FIELD_SOLVER_DIR.parents[2]
sys.path.insert(0, str(FIELD_SOLVER_DIR))

import run_fieldsolver_physical_validation as physical_runner  # noqa: E402
from fieldsolver_validation import PASS, MetricLimit, RunResult, evaluate_limits  # noqa: E402
from physical_validation import (  # noqa: E402
    EPSILON0,
    TrajectoryData,
    checked_trilinear_sample,
    closed_form_trajectory,
    coaxial_solution,
    compare_trajectories,
    compare_trajectory_to_closed_form,
    cylindrical_flux_charge,
    evaluate_p1_on_tetrahedra,
    load_thresholds,
    observed_order,
    observed_order_fit,
    parallel_plate_solution,
    require_module,
    rz_vector_to_cartesian,
    scalar_error_metrics,
    validate_potential_gradient_axis,
    vector_error_metrics,
)
from run_fieldsolver_physical_validation import (  # noqa: E402
    PhysicalContext,
    annular_point_cloud,
    azimuthal_symmetry_metrics,
    coaxial_metrics_from_samples,
    common_point_comparison_metrics,
    coordinate_matched_errors,
    entirely_node_aligned,
    fieldarray_mask_and_provenance,
    mandatory_subcase_failures,
    pv08_order_limits,
    pv10_p2_fieldsolver_config,
    rotational_refinement_points,
    run_command,
    split_pv09_metrics,
    threshold_key_for_case,
)


def test_pv09_reference_uses_configured_p2_order(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    captured: dict[str, object] = {}
    mesh = object()
    solution = object()
    monkeypatch.setattr(
        physical_runner, "load_tet_reference_mesh", lambda _path: mesh)

    def fake_solve(loaded_mesh, order, boundaries):
        captured.update(
            mesh=loaded_mesh, order=order, boundaries=boundaries)
        return solution

    monkeypatch.setattr(physical_runner, "solve_tet_reference", fake_solve)
    boundaries = {"rod_x_pos_surface": 1.0}
    assert physical_runner.solve_pv09_reference(
        tmp_path / "mesh.msh", 2, boundaries) is solution
    assert captured == {
        "mesh": mesh,
        "order": 2,
        "boundaries": boundaries,
    }


def test_ez_relative_range_uses_characteristic_field_denominator() -> None:
    points = np.asarray([
        [1.0, 0.0, 0.5],
        [0.0, 1.0, 0.5],
        [-1.0, 0.0, 0.5],
        [0.0, -1.0, 0.5],
    ])
    samples = {
        "phi": np.ones(4),
        "Ex": np.asarray([10.0, 0.0, -10.0, 0.0]),
        "Ey": np.asarray([0.0, 10.0, 0.0, -10.0]),
        "Ez": np.asarray([0.0, 2.0, 1.0, 0.5]),
    }
    metrics = azimuthal_symmetry_metrics(samples, points)
    assert metrics["Ez_azimuthal_abs_range"] == pytest.approx(2.0)
    assert metrics["Ez_azimuthal_rel_range"] == pytest.approx(
        2.0 / math.sqrt(104.0))


def test_pv10_p2_uses_explicit_tight_solver_tolerance(tmp_path: Path) -> None:
    config = pv10_p2_fieldsolver_config(
        tmp_path / "geometry.json", tmp_path / "field.h5")
    assert config["fieldsolver"]["numerics"] == {
        "tolerance": 1e-12,
        "max_iterations": 50000,
        "preconditioner": "jacobi",
    }


def test_parallel_plate_formula_sign() -> None:
    z = np.array([0.0, 0.01, 0.02])
    phi, electric = parallel_plate_solution(z, 20.0, 0.0, 0.02)

    assert np.allclose(phi, [20.0, 10.0, 0.0])
    assert np.allclose(electric[:, 2], 1000.0)
    assert np.allclose(electric[:, :2], 0.0)


def test_coaxial_formula_and_cartesian_projection() -> None:
    x = np.array([0.015, 0.0])
    y = np.array([0.0, 0.015])
    phi, electric = coaxial_solution(x, y, 0.01, 0.02, 1.0, 0.0)
    expected_er = 1.0 / (0.015 * math.log(2.0))

    assert np.all(phi > 0.0)
    assert np.all(phi < 1.0)
    assert electric[0, 0] == pytest.approx(expected_er)
    assert electric[1, 1] == pytest.approx(expected_er)


def test_rz_vector_rotation() -> None:
    rotated = rz_vector_to_cartesian(np.array([2.0]), np.array([3.0]), np.array([3.0]), np.array([4.0]))

    assert rotated.shape == (1, 3)
    assert rotated[0, 0] == pytest.approx(1.2)
    assert rotated[0, 1] == pytest.approx(1.6)
    assert rotated[0, 2] == pytest.approx(3.0)


def test_scalar_and_vector_metrics_reject_non_finite() -> None:
    with pytest.raises(ValueError, match="non-finite"):
        scalar_error_metrics(np.array([math.nan]), np.array([0.0]))
    with pytest.raises(ValueError, match="non-finite"):
        vector_error_metrics(np.array([[0.0, math.inf, 0.0]]), np.zeros((1, 3)))


def test_flux_charge_for_coaxial_field() -> None:
    radius = 0.015
    length = 0.04
    er = 1.0 / (radius * math.log(2.0))
    recovered = cylindrical_flux_charge(np.full(32, er), radius, length)
    expected = EPSILON0 * 2.0 * math.pi * radius * length * er

    assert recovered == pytest.approx(expected)


def test_observed_order_calculation_and_worsening_failure() -> None:
    orders = observed_order([0.08, 0.02, 0.005], [0.04, 0.02, 0.01])

    assert orders == pytest.approx([2.0, 2.0])
    with pytest.raises(ValueError):
        observed_order([0.08, 0.02], [0.04])


def test_observed_order_fit_uses_three_finest_levels_and_reports_r_squared() -> None:
    h_values = [0.08, 0.04, 0.02, 0.01]
    errors = [0.5, 0.04**2, 0.02**2, 0.01**2]

    order, r_squared = observed_order_fit(errors, h_values)

    assert order == pytest.approx(2.0)
    assert r_squared == pytest.approx(1.0)
    with pytest.raises(ValueError, match="at least three"):
        observed_order_fit(errors[:2], h_values[:2])


def test_thresholds_load_machine_readable_policy() -> None:
    thresholds = load_thresholds()

    assert "PV-01" in thresholds
    assert thresholds["PV-10"]["max_position_difference_m"].limit == pytest.approx(1e-9)
    assert thresholds["PV-08"]["potential_observed_order"].comparator == "min"
    assert thresholds["PV-10"]["field_precheck_E_rel_L2"].gated is True
    assert thresholds["PV-09"]["E_rel_L2"].gated is True
    assert thresholds["PV-08"]["potential_order_fit_r_squared"].limit == pytest.approx(0.9)
    assert thresholds["PV-08"]["field_order_fit_r_squared"].limit == pytest.approx(0.9)
    assert thresholds["PV-04"]["Ez_azimuthal_rel_range"].limit == pytest.approx(0.01)
    assert thresholds["PV-04"]["Ez_azimuthal_rel_range"].gated is True
    assert thresholds["PV-04"]["Ez_azimuthal_abs_range"].gated is False
    assert thresholds["PV-06"]["Ez_azimuthal_rel_range"].limit == pytest.approx(0.01)
    assert thresholds["PV-06.floating_q_tet_fem.*"]["Ez_azimuthal_rel_range"].gated is True
    assert thresholds["PV-04"]["Ez_azimuthal_rel_range"].limit == pytest.approx(0.01)
    assert thresholds["PV-04"]["Ez_azimuthal_rel_range"].gated is True
    assert thresholds["PV-04"]["Ez_azimuthal_abs_range"].gated is False
    assert thresholds["PV-06"]["Ez_azimuthal_rel_range"].limit == pytest.approx(0.01)
    assert thresholds["PV-06.floating_q_tet_fem.*"]["Ez_azimuthal_rel_range"].gated is True
    assert thresholds["PV-09"]["field_vector_correlation"].limit == pytest.approx(0.999)
    assert thresholds["PV-09"]["common_valid_point_count"].limit == pytest.approx(1000.0)
    assert thresholds["PV-09"]["reference_valid_sample_fraction"].comparator == "equal"
    assert thresholds["PV-09"]["phi_rel_L2"].gated is True
    assert thresholds["PV-09"]["Ex_rel_L2"].gated is True
    assert thresholds["PV-09"]["residual_norm"].gated is True
    assert thresholds["PV-09.quadrupole_mesh_symmetry"]["quadrupole_phi_even_x_residual"].gated is False


def test_threshold_resolution_prefers_exact_then_wildcard_then_family() -> None:
    thresholds = {
        "PV-06": {},
        "PV-06.*": {},
        "PV-06.floating_q_tet_fem": {},
    }

    assert threshold_key_for_case(thresholds, "PV-06.floating_q_tet_fem") == "PV-06.floating_q_tet_fem"
    assert threshold_key_for_case(thresholds, "PV-06.floating_q_rot_fd") == "PV-06.*"
    assert threshold_key_for_case({"PV-06": {}}, "PV-06.floating_q_rot_fd") == "PV-06"


def test_relative_ez_gate_rejects_excess_range_and_ignores_absolute_scale() -> None:
    threshold = load_thresholds()["PV-04"]["Ez_azimuthal_rel_range"]
    result = evaluate_limits(
        "PV-04.rot_fem_vs_tet",
        Path("field.h5"),
        0.0,
        {
            "Ez_azimuthal_abs_range": 5.0,
            "Ez_azimuthal_rel_range": 0.010001,
            "Ez_rms": 1.0,
            "Ez_p95_abs": 2.0,
        },
        [MetricLimit(
            "Ez_azimuthal_rel_range",
            threshold.limit,
            threshold.comparator,
        )],
    )
    assert result.status == "FAIL"
    assert "Ez_azimuthal_rel_range" in result.reason

    passing = evaluate_limits(
        "PV-04.rot_fem_vs_tet",
        Path("field.h5"),
        0.0,
        {
            "Ez_azimuthal_abs_range": 5.0,
            "Ez_azimuthal_rel_range": 0.01,
            "Ez_rms": 1.0,
            "Ez_p95_abs": 2.0,
        },
        [MetricLimit(
            "Ez_azimuthal_rel_range",
            threshold.limit,
            threshold.comparator,
        )],
    )
    assert passing.status == PASS


def test_pv08_backend_specific_order_limits() -> None:
    assert pv08_order_limits("PV-08.rot_fd_refinement") == pytest.approx((1.5, 1.2))
    assert pv08_order_limits("PV-08.rot_fem_refinement") == pytest.approx((1.5, 0.8))
    assert pv08_order_limits("PV-08.tet_fem_refinement") == pytest.approx((1.3, 0.7))
    with pytest.raises(KeyError):
        pv08_order_limits("PV-08.unknown")


def test_rotational_refinement_points_are_common_interior_and_off_grid() -> None:
    points = rotational_refinement_points()

    assert points.shape == (17 * 19, 2)
    assert np.all((points[:, 0] > 0.01) & (points[:, 0] < 0.02))
    assert np.all((points[:, 1] > 0.0) & (points[:, 1] < 0.04))
    for r_nodes, z_nodes in ((25, 81), (33, 101), (45, 141), (65, 201), (19, 61), (25, 71), (31, 91), (41, 121)):
        assert not entirely_node_aligned(
            points,
            np.linspace(0.01, 0.02, r_nodes),
            np.linspace(0.0, 0.04, z_nodes),
        )


def test_pv09_solver_metrics_are_separated_from_mesh_symmetry() -> None:
    comparison, symmetry = split_pv09_metrics(
        {
            "phi_nLinf": 1e-11,
            "E_rel_L2": 1e-11,
            "central_field_magnitude": 42.0,
            "quadrupole_phi_even_x_residual": 0.1,
            "quadrupole_phi_even_y_residual": 0.11,
        }
    )

    assert comparison == {"phi_nLinf": 1e-11, "E_rel_L2": 1e-11}
    assert symmetry == {
        "central_field_magnitude": 42.0,
        "quadrupole_phi_even_x_residual": 0.1,
        "quadrupole_phi_even_y_residual": 0.11,
    }


def test_coordinate_matched_errors_are_order_independent() -> None:
    candidate = [
        {"point_id": "a", "x": 0.0, "y": 0.0, "z": 0.0, "phi": 1.0, "Ex": 1.0, "Ey": 0.0, "Ez": 0.0},
        {"point_id": "b", "x": 1.0, "y": 0.0, "z": 0.0, "phi": 2.0, "Ex": 2.0, "Ey": 0.0, "Ez": 0.0},
        {"point_id": "c", "x": 0.0, "y": 1.0, "z": 0.0, "phi": 3.0, "Ex": 3.0, "Ey": 1.0, "Ez": 0.0},
    ]
    reference = [
        {"point_id": "a", "x": 0.0, "y": 0.0, "z": 0.0, "phi": 1.1, "Ex": 1.1, "Ey": 0.0, "Ez": 0.0, "reference_tetrahedron_index": 0},
        {"point_id": "b", "x": 1.0, "y": 0.0, "z": 0.0, "phi": 2.1, "Ex": 2.1, "Ey": 0.0, "Ez": 0.0, "reference_tetrahedron_index": 1},
        {"point_id": "c", "x": 0.0, "y": 1.0, "z": 0.0, "phi": 3.1, "Ex": 3.1, "Ey": 1.0, "Ez": 0.0, "reference_tetrahedron_index": 2},
    ]

    metrics, matched = coordinate_matched_errors(candidate, reference)
    permuted_metrics, permuted_matched = coordinate_matched_errors(candidate, [reference[2], reference[0], reference[1]])

    assert metrics == pytest.approx(permuted_metrics)
    assert matched == permuted_matched
    assert metrics["common_valid_point_count"] == pytest.approx(3.0)


def test_coordinate_matched_errors_reject_bad_point_sets() -> None:
    row = {"point_id": "a", "x": 0.0, "y": 0.0, "z": 0.0, "phi": 1.0, "Ex": 1.0, "Ey": 0.0, "Ez": 0.0}

    with pytest.raises(ValueError, match="non-unique point_id"):
        coordinate_matched_errors([row, {**row}], [row])
    with pytest.raises(ValueError, match="duplicate coordinate"):
        coordinate_matched_errors([row, {**row, "point_id": "b"}], [row])
    with pytest.raises(ValueError, match="coordinate sets differ"):
        coordinate_matched_errors([{**row, "x": 1.0}], [row])


def test_p1_evaluator_uses_committed_original_connectivity() -> None:
    fixture_path = Path(__file__).parent / "fixtures" / "connectivity_sensitive_tet_mesh.json"
    fixture = json.loads(fixture_path.read_text(encoding="utf-8"))
    nodes = np.asarray(fixture["nodes"], dtype=float)
    tets = np.asarray(fixture["tetrahedra"], dtype=int)
    nodal_values = np.asarray(fixture["nodal_values"], dtype=float)
    points = np.asarray(fixture["points"], dtype=float)

    phi, electric, tetrahedron_indices = evaluate_p1_on_tetrahedra(points, nodes, tets, nodal_values)

    assert tetrahedron_indices.tolist() == fixture["expected_tetrahedron_indices"]
    assert phi == pytest.approx(fixture["expected_phi"])
    assert electric == pytest.approx(np.asarray(fixture["expected_electric_field"], dtype=float))

    scipy_spatial = pytest.importorskip("scipy.spatial")
    delaunay_tets = {tuple(sorted(row)) for row in scipy_spatial.Delaunay(nodes).simplices.tolist()}
    supplied_tets = {tuple(sorted(row)) for row in tets.tolist()}
    assert delaunay_tets != supplied_tets


def test_missing_independent_solver_dependency_reports_clear_error() -> None:
    with pytest.raises(RuntimeError, match="Missing validation dependency"):
        require_module("definitely_missing_scikit_fem_for_icarion_test", "PV-09 independent FEM comparison")


def trajectory_data(offset: float = 0.0) -> TrajectoryData:
    time = np.array([0.0, 1.0])
    positions = np.array([[[0.0, 0.0, 0.0]], [[offset, 0.0, 0.0]]])
    velocities = np.array([[[0.0, 0.0, 0.0]], [[offset, 0.0, 0.0]]])
    ion_ids = np.array([7], dtype=np.int64)
    active = np.array([[True], [True]])
    death_time_s = np.array([-1.0])
    return TrajectoryData(time, positions, velocities, ion_ids, active, death_time_s)


def test_trajectory_comparison_detects_perturbation() -> None:
    metrics = compare_trajectories(trajectory_data(), trajectory_data(offset=1e-6))

    assert metrics["max_position_difference_m"] == pytest.approx(1e-6)
    assert metrics["max_velocity_difference_m_s"] == pytest.approx(1e-6)


def test_trajectory_comparison_rejects_time_and_id_mismatch() -> None:
    reference = trajectory_data()
    candidate = trajectory_data()
    candidate_time = TrajectoryData(candidate.time + 1.0, candidate.positions, candidate.velocities, candidate.ion_ids, candidate.active, candidate.death_time_s)
    candidate_ids = TrajectoryData(candidate.time, candidate.positions, candidate.velocities, np.array([8]), candidate.active, candidate.death_time_s)

    with pytest.raises(ValueError, match="time axes"):
        compare_trajectories(reference, candidate_time)
    with pytest.raises(ValueError, match="ion IDs"):
        compare_trajectories(reference, candidate_ids)


def test_trajectory_comparison_rejects_death_time_and_domain_mismatch() -> None:
    reference = trajectory_data()
    candidate = trajectory_data()
    changed_death = TrajectoryData(
        candidate.time,
        candidate.positions,
        candidate.velocities,
        candidate.ion_ids,
        candidate.active,
        np.array([1.0]),
    )
    changed_domain = TrajectoryData(
        candidate.time,
        candidate.positions,
        candidate.velocities,
        candidate.ion_ids,
        candidate.active,
        candidate.death_time_s,
        np.array([[0], [1]]),
    )

    with pytest.raises(ValueError, match="death_time_s"):
        compare_trajectories(reference, changed_death)
    with pytest.raises(ValueError, match="domain history"):
        compare_trajectories(reference, changed_domain)


def test_closed_form_trajectory_metrics_detect_field_independent_output() -> None:
    time = np.array([0.0, 1.0e-9, 2.0e-9])
    initial_position = np.array([[0.0, 0.0, 0.0]])
    initial_velocity = np.array([[0.0, 0.0, 0.0]])
    electric = np.array([0.0, 0.0, 1000.0])
    charge_c = 1.602176634e-19
    mass_kg = 19.02 * 1.66053906660e-27
    positions, velocities = closed_form_trajectory(time, initial_position, initial_velocity, electric, charge_c, mass_kg)
    observed = TrajectoryData(time, positions, velocities, np.array([1]), np.array([[True], [True], [True]]), np.array([-1.0]))
    zero_field_observed = TrajectoryData(
        time,
        np.broadcast_to(initial_position, positions.shape).copy(),
        np.broadcast_to(initial_velocity, velocities.shape).copy(),
        np.array([1]),
        np.array([[True], [True], [True]]),
        np.array([-1.0]),
    )

    good = compare_trajectory_to_closed_form(observed, initial_position, initial_velocity, electric, charge_c, mass_kg, "runtime")
    bad = compare_trajectory_to_closed_form(zero_field_observed, initial_position, initial_velocity, electric, charge_c, mass_kg, "runtime")

    assert good["runtime_max_velocity"] == pytest.approx(0.0)
    assert bad["runtime_max_velocity"] > 1e-6


def test_physical_runner_zero_cases_fail(tmp_path: Path) -> None:
    completed = subprocess.run(
        [
            sys.executable,
            str(FIELD_SOLVER_DIR / "run_fieldsolver_physical_validation.py"),
            "--case",
            "PV-DOES-NOT-EXIST",
            "--output-dir",
            str(tmp_path / "run"),
        ],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        env={**os.environ, "PYTHONPATH": str(FIELD_SOLVER_DIR)},
    )

    assert completed.returncode != 0
    assert "Unknown physical validation case" in completed.stdout


def test_physical_runner_rejects_missing_executables_and_writes_outputs(tmp_path: Path) -> None:
    run_dir = tmp_path / "physical"
    completed = subprocess.run(
        [
            sys.executable,
            str(FIELD_SOLVER_DIR / "run_fieldsolver_physical_validation.py"),
            "--preset",
            "smoke",
            "--fieldsolver",
            str(tmp_path / "missing_fieldsolver"),
            "--icarion-main",
            str(tmp_path / "missing_icarion_main"),
            "--builder",
            str(tmp_path / "missing_builder"),
            "--output-dir",
            str(run_dir),
        ],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        env={**os.environ, "PYTHONPATH": str(FIELD_SOLVER_DIR)},
    )

    assert completed.returncode == 1
    assert "does not exist" in completed.stdout
    for name in ("summary.csv", "summary.json", "physical_validation_manifest.json", "report.md"):
        assert (run_dir / name).exists()
    summary = (run_dir / "summary.csv").read_text(encoding="utf-8")
    assert "PV-10" in summary
    assert "missing_fieldsolver" in summary


def write_pv10_mock_fieldsolver(path: Path, mode: str = "correct") -> None:
    path.write_text(
        f"""#!/usr/bin/env python3
import json
import sys
from pathlib import Path
import h5py
import numpy as np

mode = {mode!r}
config = json.loads(Path(sys.argv[sys.argv.index("--config") + 1]).read_text())
out = Path(config["fieldsolver"]["outputs"][0]["path"])
grid = config["fieldsolver"]["outputs"][0]["grid"]
x = np.asarray(grid["x_m"], dtype=float)
y = np.asarray(grid["y_m"], dtype=float)
z = np.asarray(grid["z_m"], dtype=float)
shape = (len(x), len(y), len(z))
zz = z[None, None, :]
phi = np.broadcast_to(20.0 - 1000.0 * zz, shape).copy()
ez = np.full(shape, 1000.0)
if mode == "zero":
    phi[...] = 0.0
    ez[...] = 0.0
elif mode == "reversed":
    ez[...] = -1000.0
out.parent.mkdir(parents=True, exist_ok=True)
with h5py.File(out, "w") as h:
    h.attrs["icarion_artifact_type"] = "field_array"
    h.attrs["field_array_format_version"] = "1.0.0"
    h.attrs["coordinate_system"] = "cartesian"
    h.attrs["axis_order"] = "x,y,z"
    h.attrs["storage_order"] = "C"
    h.attrs["indexing_semantics"] = "field[ix,iy,iz]"
    h.attrs["electric_field_convention"] = "E=-grad(phi)"
    h.attrs["validity_semantics"] = "valid_mask=1:usable;0:invalid"
    h.attrs["invalid_value_semantics"] = "NaN where valid_mask=0"
    h.attrs["units_coordinates"] = "m"
    h.attrs["units_field"] = "V/m"
    h.attrs["units_potential"] = "V"
    for name, values in (("x", x), ("y", y), ("z", z)):
        ds = h.create_dataset(name, data=values)
        ds.attrs["units"] = "m"
    for name, values, component in (("Ex", np.zeros(shape), "x"), ("Ey", np.zeros(shape), "y"), ("Ez", ez, "z")):
        ds = h.create_dataset(name, data=values)
        ds.attrs["units"] = "V/m"
        ds.attrs["component"] = component
    ds = h.create_dataset("phi", data=phi)
    ds.attrs["units"] = "V"
    h.create_dataset("valid_mask", data=np.ones(shape, dtype=np.uint8))
""",
        encoding="utf-8",
    )
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


def write_pv10_mock_runtime(path: Path, ignore_fields: bool = False) -> None:
    path.write_text(
        f"""#!/usr/bin/env python3
import json
import sys
from pathlib import Path
import h5py
import numpy as np

ignore_fields = {ignore_fields!r}
ROOT = Path({str(ROOT)!r})
cfg = json.loads(Path(sys.argv[1]).read_text())
sim = cfg["simulation"]
dt = float(sim["dt_s"])
total = float(sim["total_time_s"])
write_interval = int(sim["write_interval"])
times = np.arange(write_interval * dt, total + 0.1 * dt, write_interval * dt)
fields = cfg["domains"][0]["fields"]
if ignore_fields:
    electric_z = 1000.0
elif "DC" in fields:
    electric_z = float(fields["DC"]["axial_V"]) / 0.02
else:
    electric_z = 0.0
    for term in fields["field_array_terms"]:
        with h5py.File(term["file"], "r") as h:
            electric_z += float(np.mean(np.asarray(h["Ez"]))) * float(term["constant_V"])
mass_kg = 19.02 * 1.66053906660e-27
charge_c = 1.602176634e-19
acc = charge_c * electric_z / mass_kg
pos0 = np.array([0.0, 0.0, 0.005])
vel0 = np.array([10.0, -5.0, 20.0])
positions = np.zeros((len(times), 1, 3))
velocities = np.zeros((len(times), 1, 3))
for i, t in enumerate(times):
    positions[i, 0, :] = pos0 + vel0 * t + np.array([0.0, 0.0, 0.5 * acc * t * t])
    velocities[i, 0, :] = vel0 + np.array([0.0, 0.0, acc * t])
out_dir = Path(cfg["output"]["folder"])
out_dir.mkdir(parents=True, exist_ok=True)
with h5py.File(out_dir / cfg["output"]["trajectory_file"], "w") as h:
    h.create_dataset("/trajectory/time", data=times)
    h.create_dataset("/trajectory/positions", data=positions)
    h.create_dataset("/trajectory/velocities", data=velocities)
    h.create_dataset("/trajectory/ion_ids", data=np.array([1], dtype=np.int64))
    h.create_dataset("/ions/death_time_s", data=np.array([-1.0]))
""",
        encoding="utf-8",
    )
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


def run_pv10_mock_campaign(tmp_path: Path, field_mode: str = "correct", ignore_fields: bool = False, *extra_args: str) -> subprocess.CompletedProcess[str]:
    fieldsolver = tmp_path / f"mock_fieldsolver_{field_mode}.py"
    runtime = tmp_path / f"mock_runtime_{'ignore' if ignore_fields else 'field'}.py"
    write_pv10_mock_fieldsolver(fieldsolver, field_mode)
    write_pv10_mock_runtime(runtime, ignore_fields)
    return subprocess.run(
        [
            sys.executable,
            str(FIELD_SOLVER_DIR / "run_fieldsolver_physical_validation.py"),
            "--case",
            "PV-10",
            "--fieldsolver",
            str(fieldsolver),
            "--icarion-main",
            str(runtime),
            "--output-dir",
            str(tmp_path / "pv10_campaign"),
            *extra_args,
        ],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        env={**os.environ, "PYTHONPATH": str(FIELD_SOLVER_DIR)},
    )


def test_pv10_positive_mock_campaign_passes_unit_and_scale(tmp_path: Path) -> None:
    completed = run_pv10_mock_campaign(tmp_path)

    assert completed.returncode == 0
    assert "PASS PV-10.unit.dt" in completed.stdout
    assert "PASS PV-10.scale_0p4.dt_half" in completed.stdout
    rows = {
        row["case"]: row
        for row in csv.DictReader((tmp_path / "pv10_campaign" / "summary.csv").open("r", encoding="utf-8"))
    }
    assert rows["PV-10.unit.dt"]["dt_half_velocity_error_growth"] == ""
    assert rows["PV-10.scale_0p4.dt"]["dt_half_position_error_growth"] == ""
    assert rows["PV-10.unit.dt_half"]["dt_half_velocity_error_growth"] != ""
    assert rows["PV-10.scale_0p4.dt_half"]["dt_half_position_error_growth"] != ""


@pytest.mark.parametrize(
    ("field_mode", "ignore_fields", "extra_args", "expected_metric"),
    [
        ("zero", True, (), "field_precheck_E_rel_L2"),
        ("reversed", False, (), "field_precheck_E_rel_L2"),
        ("correct", False, ("--pv10-negative-control", "perturbed_trajectory"), "fieldarray_runtime_vs_closed_form_max_position"),
        ("correct", False, ("--pv10-negative-control", "wrong_runtime_scale"), "fieldarray_runtime_vs_closed_form_max_velocity"),
    ],
)
def test_pv10_mock_campaign_negative_controls_fail(
    tmp_path: Path,
    field_mode: str,
    ignore_fields: bool,
    extra_args: tuple[str, ...],
    expected_metric: str,
) -> None:
    completed = run_pv10_mock_campaign(tmp_path, field_mode, ignore_fields, *extra_args)

    assert completed.returncode == 1
    assert expected_metric in completed.stdout


def write_hanging_fieldsolver(path: Path, child_pid_file: Path) -> None:
    path.write_text(
        f"""#!/usr/bin/env python3
import signal
import subprocess
import sys
import time
from pathlib import Path

signal.signal(signal.SIGTERM, signal.SIG_IGN)
child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
Path({str(child_pid_file)!r}).write_text(str(child.pid), encoding="utf-8")
while True:
    time.sleep(1)
""",
        encoding="utf-8",
    )
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


def test_hanging_fieldsolver_times_out_and_child_is_terminated(tmp_path: Path) -> None:
    fieldsolver = tmp_path / "hanging_fieldsolver.py"
    child_pid_file = tmp_path / "child.pid"
    write_hanging_fieldsolver(fieldsolver, child_pid_file)
    result = run_command(
        [str(fieldsolver)],
        tmp_path / "timeout_run",
        tmp_path / "timeout_run" / "stdout.txt",
        tmp_path / "timeout_run" / "stderr.txt",
        timeout_s=1.0,
    )

    assert result.timed_out is True
    assert result.returncode != 0
    assert child_pid_file.exists(), "Mock did not reach its child-process control"
    child_pid = int(child_pid_file.read_text(encoding="utf-8"))
    if os.name == "nt":
        import ctypes
        from ctypes import wintypes
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
        kernel.OpenProcess.restype = wintypes.HANDLE
        kernel.WaitForSingleObject.argtypes = [wintypes.HANDLE, wintypes.DWORD]
        kernel.WaitForSingleObject.restype = wintypes.DWORD
        kernel.CloseHandle.argtypes = [wintypes.HANDLE]
        handle = kernel.OpenProcess(0x00100000, False, child_pid)  # SYNCHRONIZE
        if handle:
            try:
                assert kernel.WaitForSingleObject(handle, 3000) == 0
            finally:
                kernel.CloseHandle(handle)
        else:
            assert ctypes.get_last_error() == 87  # Process no longer exists.
    else:
        time_limit = time.time() + 3.0
        while time.time() < time_limit:
            try:
                os.kill(child_pid, 0)
            except ProcessLookupError:
                break
            time.sleep(0.1)
        with pytest.raises(ProcessLookupError):
            os.kill(child_pid, 0)


def write_minimal_provenance_field(path: Path, mesh: Path, *, source_backend: str | None = "fem_tet", source_mesh: Path | None = None) -> None:
    source_mesh = mesh if source_mesh is None else source_mesh
    values = np.zeros((2, 2, 2), dtype=float)
    with h5py.File(path, "w") as h:
        h.attrs["icarion_artifact_type"] = "field_array"
        h.attrs["field_array_format_version"] = "1.0.0"
        h.attrs["coordinate_system"] = "cartesian"
        h.attrs["axis_order"] = "x,y,z"
        h.attrs["storage_order"] = "C"
        h.attrs["indexing_semantics"] = "field[ix,iy,iz]"
        h.attrs["electric_field_convention"] = "E=-grad(phi)"
        h.attrs["validity_semantics"] = "valid_mask=1:usable;0:invalid"
        h.attrs["invalid_value_semantics"] = "NaN where valid_mask=0"
        h.attrs["units_coordinates"] = "m"
        h.attrs["units_field"] = "V/m"
        h.attrs["units_potential"] = "V"
        h.attrs["geometry_kind"] = "imported_mesh"
        if source_backend is not None:
            h.attrs["source_backend"] = source_backend
        h.attrs["source_mesh_file"] = str(source_mesh)
        for name in ("x", "y", "z"):
            ds = h.create_dataset(name, data=np.array([0.0, 1.0]))
            ds.attrs["units"] = "m"
        for name, component in (("Ex", "x"), ("Ey", "y"), ("Ez", "z")):
            ds = h.create_dataset(name, data=values)
            ds.attrs["units"] = "V/m"
            ds.attrs["component"] = component
        ds = h.create_dataset("phi", data=values)
        ds.attrs["units"] = "V"
        h.create_dataset("valid_mask", data=np.ones(values.shape, dtype=np.uint8))


def test_pv07_provenance_requires_backend_and_expected_mesh(tmp_path: Path) -> None:
    mesh = tmp_path / "mesh.msh"
    mesh.write_text("mesh", encoding="utf-8")
    field = tmp_path / "field.h5"
    write_minimal_provenance_field(field, mesh)

    mask, provenance = fieldarray_mask_and_provenance(field, mesh)
    assert mask.shape == (2, 2, 2)
    assert provenance["source_backend"] == "fem_tet"

    missing_backend = tmp_path / "missing_backend.h5"
    write_minimal_provenance_field(missing_backend, mesh, source_backend=None)
    with pytest.raises(ValueError, match="source_backend"):
        fieldarray_mask_and_provenance(missing_backend, mesh)

    wrong_backend = tmp_path / "wrong_backend.h5"
    write_minimal_provenance_field(wrong_backend, mesh, source_backend="rotational_symmetric_fd")
    with pytest.raises(ValueError, match="source_backend"):
        fieldarray_mask_and_provenance(wrong_backend, mesh)

    other_mesh = tmp_path / "other.msh"
    other_mesh.write_text("other", encoding="utf-8")
    wrong_mesh = tmp_path / "wrong_mesh.h5"
    write_minimal_provenance_field(wrong_mesh, mesh, source_mesh=other_mesh)
    with pytest.raises(ValueError, match="source_mesh_file"):
        fieldarray_mask_and_provenance(wrong_mesh, mesh)


def test_release_pv05_reports_missing_rot_fem_and_tet_subcases(tmp_path: Path) -> None:
    completed = subprocess.run(
        [
            sys.executable,
            str(FIELD_SOLVER_DIR / "run_fieldsolver_physical_validation.py"),
            "--preset",
            "release",
            "--case",
            "PV-05",
            "--fieldsolver",
            str(tmp_path / "missing_fieldsolver"),
            "--output-dir",
            str(tmp_path / "release_pv05"),
        ],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        env={**os.environ, "PYTHONPATH": str(FIELD_SOLVER_DIR)},
    )

    assert completed.returncode == 1
    assert "PV-05.rot_fem" in completed.stdout
    assert "PV-05.tet_fem" in completed.stdout


def write_fieldarray_v1(path: Path, x: np.ndarray, y: np.ndarray, z: np.ndarray, ex: np.ndarray, ey: np.ndarray, ez: np.ndarray, phi: np.ndarray) -> None:
    shape = (x.size, y.size, z.size)
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as h:
        h.attrs["icarion_artifact_type"] = "field_array"
        h.attrs["field_array_format_version"] = "1.0.0"
        h.attrs["coordinate_system"] = "cartesian"
        h.attrs["axis_order"] = "x,y,z"
        h.attrs["storage_order"] = "C"
        h.attrs["indexing_semantics"] = "field[ix,iy,iz]"
        h.attrs["electric_field_convention"] = "E=-grad(phi)"
        h.attrs["validity_semantics"] = "valid_mask=1:usable;0:invalid"
        h.attrs["invalid_value_semantics"] = "NaN where valid_mask=0"
        h.attrs["units_coordinates"] = "m"
        h.attrs["units_field"] = "V/m"
        h.attrs["units_potential"] = "V"
        for name, axis in (("x", x), ("y", y), ("z", z)):
            ds = h.create_dataset(name, data=axis)
            ds.attrs["units"] = "m"
        for name, values, component in (("Ex", ex, "x"), ("Ey", ey, "y"), ("Ez", ez, "z")):
            ds = h.create_dataset(name, data=values)
            ds.attrs["units"] = "V/m"
            ds.attrs["component"] = component
        ds = h.create_dataset("phi", data=phi)
        ds.attrs["units"] = "V"
        h.create_dataset("valid_mask", data=np.ones(shape, dtype=np.uint8))


def write_campaign_mock_fieldsolver(path: Path, mode: str) -> None:
    path.write_text(
        f"""#!/usr/bin/env python3
import json
import sys
from pathlib import Path
import h5py
import numpy as np

mode = {mode!r}
config = json.loads(Path(sys.argv[sys.argv.index("--config") + 1]).read_text())
fs = config["fieldsolver"]
out = Path(fs["outputs"][0]["path"])
grid = fs["outputs"][0]["grid"]
x = np.asarray(grid["x_m"], dtype=float)
y = np.asarray(grid["y_m"], dtype=float)
z = np.asarray(grid["z_m"], dtype=float)
shape = (x.size, y.size, z.size)
ex = np.zeros(shape)
ey = np.zeros(shape)
ez = np.zeros(shape)
phi = np.zeros(shape)
if mode == "neumann_wrong_sign":
    g = 0.0
    for boundary in fs.get("boundaries", []):
        if boundary.get("type") == "neumann" and boundary.get("target") in ("z_max", "top"):
            g = float(boundary.get("normal_dphi_dn_V_per_m", 0.0))
    ez[...] = g
out.parent.mkdir(parents=True, exist_ok=True)
with h5py.File(out, "w") as h:
    h.attrs["icarion_artifact_type"] = "field_array"
    h.attrs["field_array_format_version"] = "1.0.0"
    h.attrs["coordinate_system"] = "cartesian"
    h.attrs["axis_order"] = "x,y,z"
    h.attrs["storage_order"] = "C"
    h.attrs["indexing_semantics"] = "field[ix,iy,iz]"
    h.attrs["electric_field_convention"] = "E=-grad(phi)"
    h.attrs["validity_semantics"] = "valid_mask=1:usable;0:invalid"
    h.attrs["invalid_value_semantics"] = "NaN where valid_mask=0"
    h.attrs["units_coordinates"] = "m"
    h.attrs["units_field"] = "V/m"
    h.attrs["units_potential"] = "V"
    for name, axis in (("x", x), ("y", y), ("z", z)):
        ds = h.create_dataset(name, data=axis)
        ds.attrs["units"] = "m"
    for name, values, component in (("Ex", ex, "x"), ("Ey", ey, "y"), ("Ez", ez, "z")):
        ds = h.create_dataset(name, data=values)
        ds.attrs["units"] = "V/m"
        ds.attrs["component"] = component
    ds = h.create_dataset("phi", data=phi)
    ds.attrs["units"] = "V"
    h.create_dataset("valid_mask", data=np.ones(shape, dtype=np.uint8))
""",
        encoding="utf-8",
    )
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


def write_mock_geometry_builder(path: Path) -> None:
    path.write_text(
        """#!/usr/bin/env python3
import hashlib
import json
import sys
from pathlib import Path

spec = Path(sys.argv[1])
mesh = Path(sys.argv[sys.argv.index("--mesh-output") + 1])
manifest = Path(sys.argv[sys.argv.index("--geometry-output") + 1])
mesh.parent.mkdir(parents=True, exist_ok=True)
manifest.parent.mkdir(parents=True, exist_ok=True)
mesh.write_text("$MeshFormat\\n2.2 0 8\\n$EndMeshFormat\\n", encoding="utf-8")

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

manifest.write_text(json.dumps({
    "source": "inline",
    "type": "imported_mesh",
    "fieldsolver_geometry_format_version": "1.0.0",
    "mesh_file": str(mesh),
    "mesh_manifest": {
        "format": "gmsh",
        "msh_version": "2.2",
        "encoding": "ascii",
        "dimension": 3,
        "sha256": sha(mesh),
        "source_spec": str(spec),
        "source_spec_sha256": sha(spec),
        "builder": "mock",
    },
    "physical_groups": [
        {"id": "inner_surface", "name": "inner", "dimension": 2, "tag": 1, "entity_count": 1, "element_count": 1},
        {"id": "outer_surface", "name": "outer", "dimension": 2, "tag": 2, "entity_count": 1, "element_count": 1},
        {"id": "z_min_surface", "name": "zmin", "dimension": 2, "tag": 3, "entity_count": 1, "element_count": 1},
        {"id": "z_max_surface", "name": "zmax", "dimension": 2, "tag": 4, "entity_count": 1, "element_count": 1},
        {"id": "vacuum_volume", "name": "vacuum", "dimension": 3, "tag": 1, "entity_count": 1, "element_count": 1}
    ],
    "electrodes": [
        {"id": "inner", "physical_group": "inner_surface"},
        {"id": "outer", "physical_group": "outer_surface"},
        {"id": "z_min_face", "physical_group": "z_min_surface"},
        {"id": "z_max_face", "physical_group": "z_max_surface"}
    ]
}, indent=2) + "\\n", encoding="utf-8")
""",
        encoding="utf-8",
    )
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


def write_annular_mock_fieldsolver(path: Path, mode: str) -> None:
    path.write_text(
        f"""#!/usr/bin/env python3
import json
import math
import sys
from pathlib import Path
import h5py
import numpy as np

mode = {mode!r}
config = json.loads(Path(sys.argv[sys.argv.index("--config") + 1]).read_text())
fs = config["fieldsolver"]
out = Path(fs["outputs"][0]["path"])
grid = fs["outputs"][0]["grid"]
x = np.asarray(grid["x_m"], dtype=float)
y = np.asarray(grid["y_m"], dtype=float)
z = np.asarray(grid["z_m"], dtype=float)
shape = (x.size, y.size, z.size)
xx = x[:, None, None]
yy = y[None, :, None]
xb = np.broadcast_to(xx, shape)
yb = np.broadcast_to(yy, shape)
rr = np.sqrt(xb * xb + yb * yb)
theta = np.arctan2(yb, xb)
log_ratio = math.log(2.0)
phi = np.zeros(shape)
er = np.zeros(shape)
inside = rr > 0.0
phi[inside] = np.log(0.02 / rr[inside]) / log_ratio
er[inside] = 1.0 / (rr[inside] * log_ratio)
etheta = np.zeros(shape)
if mode == "zero":
    phi[...] = 0.0
    er[...] = 0.0
elif fs.get("backend") == "fem_tet" and mode == "pv04_etheta_sector":
    sector = (theta >= 0.0) & (theta < math.pi / 6.0)
    etheta[sector] = 0.03 * er[sector]
elif fs.get("backend") == "fem_tet" and mode == "pv04_er_sector":
    sector = (theta >= 0.0) & (theta < math.pi / 6.0)
    er[sector] *= 1.03
ex = np.zeros(shape)
ey = np.zeros(shape)
ex[inside] = er[inside] * xb[inside] / rr[inside] - etheta[inside] * yb[inside] / rr[inside]
ey[inside] = er[inside] * yb[inside] / rr[inside] + etheta[inside] * xb[inside] / rr[inside]
ez = np.zeros(shape)
out.parent.mkdir(parents=True, exist_ok=True)
with h5py.File(out, "w") as h:
    h.attrs["icarion_artifact_type"] = "field_array"
    h.attrs["field_array_format_version"] = "1.0.0"
    h.attrs["coordinate_system"] = "cartesian"
    h.attrs["axis_order"] = "x,y,z"
    h.attrs["storage_order"] = "C"
    h.attrs["indexing_semantics"] = "field[ix,iy,iz]"
    h.attrs["electric_field_convention"] = "E=-grad(phi)"
    h.attrs["validity_semantics"] = "valid_mask=1:usable;0:invalid"
    h.attrs["invalid_value_semantics"] = "NaN where valid_mask=0"
    h.attrs["units_coordinates"] = "m"
    h.attrs["units_field"] = "V/m"
    h.attrs["units_potential"] = "V"
    for name, axis in (("x", x), ("y", y), ("z", z)):
        ds = h.create_dataset(name, data=axis)
        ds.attrs["units"] = "m"
    for name, values, component in (("Ex", ex, "x"), ("Ey", ey, "y"), ("Ez", ez, "z")):
        ds = h.create_dataset(name, data=values)
        ds.attrs["units"] = "V/m"
        ds.attrs["component"] = component
    ds = h.create_dataset("phi", data=phi)
    ds.attrs["units"] = "V"
    h.create_dataset("valid_mask", data=np.ones(shape, dtype=np.uint8))
""",
        encoding="utf-8",
    )
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


def write_pv06_mock_fieldsolver(path: Path, mode: str) -> None:
    script = r"""#!/usr/bin/env python3
import json
import math
import sys
from pathlib import Path

import h5py
import numpy as np


MODE = __MODE__
config = json.loads(Path(sys.argv[sys.argv.index("--config") + 1]).read_text())
fs = config["fieldsolver"]
backend = fs.get("backend")


def charge_sign():
    for boundary in fs.get("boundaries", []):
        if boundary.get("type") == "floating_potential":
            value = float(boundary.get("constraint", {}).get("value", 0.0))
            if MODE == "pv06_ignored_sign":
                return 1.0
            return 1.0 if value >= 0.0 else -1.0
    return 1.0


def coaxial_field(x, y, z):
    sign = charge_sign()
    target_voltage = 0.75 * sign
    inner = 0.01
    outer = 0.02
    log_ratio = math.log(outer / inner)
    shape = (x.size, y.size, z.size)
    xx = np.broadcast_to(x[:, None, None], shape)
    yy = np.broadcast_to(y[None, :, None], shape)
    rr = np.sqrt(xx * xx + yy * yy)
    theta = np.arctan2(yy, xx)
    phi = np.zeros(shape)
    er = np.zeros(shape)
    inside = rr > 0.0
    phi[inside] = target_voltage * np.log(outer / rr[inside]) / log_ratio
    er[inside] = target_voltage / (rr[inside] * log_ratio)
    etheta = np.zeros(shape)
    ez = np.zeros(shape)

    if MODE == "pv06_wrong_bulk":
        phi[...] = 0.0
        er[...] = 0.0
    elif MODE == "pv06_one_line":
        line = (np.abs(yy) < 1e-14) & (xx > 0.0)
        phi = np.where(line, phi, 0.0)
        er = np.where(line, er, 0.0)
    elif MODE == "pv06_one_radius":
        er[inside] *= 0.013 / rr[inside]
    elif MODE == "pv06_tet_bad_fit" and backend == "fem_tet":
        phi[inside] += 0.04 * np.sin(900.0 * rr[inside])
    elif MODE == "pv06_tet_nonfinite_fit" and backend == "fem_tet":
        phi[inside] = np.nan

    ex = np.zeros(shape)
    ey = np.zeros(shape)
    ex[inside] = er[inside] * xx[inside] / rr[inside] - etheta[inside] * yy[inside] / rr[inside]
    ey[inside] = er[inside] * yy[inside] / rr[inside] + etheta[inside] * xx[inside] / rr[inside]
    return phi, ex, ey, ez


def write_cartesian(output):
    grid = output["grid"]
    x = np.asarray(grid["x_m"], dtype=float)
    y = np.asarray(grid["y_m"], dtype=float)
    z = np.asarray(grid["z_m"], dtype=float)
    phi, ex, ey, ez = coaxial_field(x, y, z)
    out = Path(output["path"])
    out.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out, "w") as h:
        h.attrs["icarion_artifact_type"] = "field_array"
        h.attrs["field_array_format_version"] = "1.0.0"
        h.attrs["coordinate_system"] = "cartesian"
        h.attrs["axis_order"] = "x,y,z"
        h.attrs["storage_order"] = "C"
        h.attrs["indexing_semantics"] = "field[ix,iy,iz]"
        h.attrs["electric_field_convention"] = "E=-grad(phi)"
        h.attrs["validity_semantics"] = "valid_mask=1:usable;0:invalid"
        h.attrs["invalid_value_semantics"] = "NaN where valid_mask=0"
        h.attrs["units_coordinates"] = "m"
        h.attrs["units_field"] = "V/m"
        h.attrs["units_potential"] = "V"
        for name, axis in (("x", x), ("y", y), ("z", z)):
            ds = h.create_dataset(name, data=axis)
            ds.attrs["units"] = "m"
        for name, values, component in (("Ex", ex, "x"), ("Ey", ey, "y"), ("Ez", ez, "z")):
            ds = h.create_dataset(name, data=values)
            ds.attrs["units"] = "V/m"
            ds.attrs["component"] = component
        ds = h.create_dataset("phi", data=phi)
        ds.attrs["units"] = "V"
        h.create_dataset("valid_mask", data=np.ones(phi.shape, dtype=np.uint8))


def write_native_rz(output):
    sign = charge_sign()
    r = np.linspace(0.01, 0.02, 31)
    z = np.linspace(0.0, 0.04, 41)
    rr = r[:, None]
    phi = sign * 0.75 * np.log(0.02 / rr) / math.log(2.0)
    if MODE == "pv06_wrong_bulk":
        phi = np.broadcast_to(phi, (r.size, z.size)).copy()
    else:
        phi = np.broadcast_to(phi, (r.size, z.size)).copy()
    er = sign * 0.75 / (rr * math.log(2.0))
    er = np.broadcast_to(er, (r.size, z.size)).copy()
    ez = np.zeros((r.size, z.size))
    out = Path(output["path"])
    out.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out, "w") as h:
        h.create_dataset("r", data=r)
        h.create_dataset("z", data=z)
        h.create_dataset("phi", data=phi)
        h.create_dataset("Er", data=er)
        h.create_dataset("Ez", data=ez)
        h.create_dataset("valid_mask", data=np.ones(phi.shape, dtype=np.uint8))


for output in fs.get("outputs", []):
    kind = output.get("kind", "cartesian_field_array")
    if MODE == "pv06_missing_negative" and charge_sign() < 0:
        continue
    if MODE == "pv06_missing_negative_rz" and charge_sign() < 0 and kind == "rotational_symmetric_rz":
        continue
    if kind == "rotational_symmetric_rz":
        write_native_rz(output)
    else:
        write_cartesian(output)
"""
    path.write_text(script.replace("__MODE__", repr(mode)), encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


def run_mock_physical_campaign(tmp_path: Path, case_id: str, mode: str, preset: str = "release") -> subprocess.CompletedProcess[str]:
    fieldsolver = tmp_path / f"mock_{mode}.py"
    builder = tmp_path / "mock_builder.py"
    write_campaign_mock_fieldsolver(fieldsolver, mode)
    write_mock_geometry_builder(builder)
    return subprocess.run(
        [
            sys.executable,
            str(FIELD_SOLVER_DIR / "run_fieldsolver_physical_validation.py"),
            "--preset",
            preset,
            "--case",
            case_id,
            "--fieldsolver",
            str(fieldsolver),
            "--builder",
            str(builder),
            "--output-dir",
            str(tmp_path / f"campaign_{case_id}_{mode}"),
        ],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        env={**os.environ, "PYTHONPATH": str(FIELD_SOLVER_DIR)},
    )


def run_mock_pv06_campaign(tmp_path: Path, mode: str) -> tuple[subprocess.CompletedProcess[str], Path]:
    fieldsolver = tmp_path / f"pv06_{mode}.py"
    builder = tmp_path / "mock_builder.py"
    output_dir = tmp_path / f"campaign_PV06_{mode}"
    write_pv06_mock_fieldsolver(fieldsolver, mode)
    write_mock_geometry_builder(builder)
    completed = subprocess.run(
        [
            sys.executable,
            str(FIELD_SOLVER_DIR / "run_fieldsolver_physical_validation.py"),
            "--preset",
            "release",
            "--case",
            "PV-06",
            "--fieldsolver",
            str(fieldsolver),
            "--builder",
            str(builder),
            "--output-dir",
            str(output_dir),
        ],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        env={**os.environ, "PYTHONPATH": str(FIELD_SOLVER_DIR)},
    )
    return completed, output_dir


@pytest.mark.parametrize("mode", ["pv06_correct", "pv06_missing_negative", "pv06_missing_negative_rz",
                                  "pv06_removed_after_solve"])
def test_pv06_native_artifacts_bound_after_both_solves(tmp_path: Path, monkeypatch, mode: str) -> None:
    solver = tmp_path / "solver.py"
    builder = tmp_path / "builder.py"
    write_pv06_mock_fieldsolver(solver, mode)
    write_mock_geometry_builder(builder)
    ctx = PhysicalContext(
        output_dir=tmp_path, thresholds=load_thresholds(), fieldsolver=solver,
        icarion_main=None, builder=builder, reference_solver="off", preset="release",
        builder_timeout_s=30, fieldsolver_timeout_s=30, runtime_timeout_s=30,
    )
    original_run = physical_runner.run_real_field_case
    originals = {}

    def capture(*args, **kwargs):
        result = original_run(*args, **kwargs)
        originals[result.case] = result
        if mode == "pv06_removed_after_solve" and result.case.endswith(".-Q") and "rot_" in result.case:
            native = result.output.with_suffix(".rz.h5")
            native.unlink()
        return result

    monkeypatch.setattr(physical_runner, "run_real_field_case", capture)
    case_dir = tmp_path / "PV-06"
    results = physical_runner.run_pv06(ctx, case_dir)
    rows = {row.case: row for row in results}
    inventory = json.loads((ROOT / "validation/fieldsolver/release_evidence_inventory.json").read_text())["stages"]["p2"]
    for backend in ("rot_fd", "rot_fem"):
        name = f"PV-06.floating_q_{backend}"
        expected = {f"{sign}_native_rz": physical_runner.sha256_file(
            case_dir / "field" / f"{name}.q_{suffix}.rz.h5")
            for sign, suffix in (("+Q", "pos"), ("-Q", "neg"))}
        assert expected["+Q_native_rz"] is not None
        assert (expected["-Q_native_rz"] is not None) == (mode == "pv06_correct")
        for suffix in (".+Q", ".-Q", ""):
            row = rows[name + suffix]
            stored = json.loads((case_dir / row.case / "metrics.json").read_text())
            for key, digest in expected.items():
                assert row.artifacts[key] == stored["artifacts"][key] == digest
            assert stored["metrics"] == row.metrics
            assert stored["limits"] == (row.limits or {})
            assert stored["status"] == row.status
            if mode == "pv06_correct":
                assert row.status == PASS
                spec = inventory[row.case]
                assert row.limits == spec["limits"]
                assert set(spec["metrics"]) <= row.metrics.keys()
                assert all(row.artifacts[key] for key in spec["artifacts"])
            if suffix:
                before = originals[row.case]
                assert (row.metrics, row.limits, row.status, row.reason, row.seconds) == (
                    before.metrics, before.limits, before.status, before.reason, before.seconds)
                assert not any(key in before.artifacts for key in expected)
        assert rows[name].status == (PASS if mode == "pv06_correct" else "FAIL")
    if mode != "pv06_missing_negative":
        assert rows["PV-06.floating_q_tet_fem"].status == PASS


def campaign_output_text(completed: subprocess.CompletedProcess[str], output_dir: Path) -> str:
    chunks = [completed.stdout]
    for name in ("summary.json", "summary.csv", "report.md"):
        path = output_dir / name
        if path.exists():
            chunks.append(path.read_text(encoding="utf-8"))
    return "\n".join(chunks)


def run_mock_pv04_campaign(tmp_path: Path, mode: str) -> subprocess.CompletedProcess[str]:
    fieldsolver = tmp_path / f"annular_{mode}.py"
    builder = tmp_path / "mock_builder.py"
    write_annular_mock_fieldsolver(fieldsolver, mode)
    write_mock_geometry_builder(builder)
    return subprocess.run(
        [
            sys.executable,
            str(FIELD_SOLVER_DIR / "run_fieldsolver_physical_validation.py"),
            "--preset",
            "release",
            "--case",
            "PV-04",
            "--fieldsolver",
            str(fieldsolver),
            "--builder",
            str(builder),
            "--output-dir",
            str(tmp_path / f"campaign_PV04_{mode}"),
        ],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        env={**os.environ, "PYTHONPATH": str(FIELD_SOLVER_DIR)},
    )


def test_campaign_pv03_common_mode_zero_fields_fail_analytical_gates(tmp_path: Path) -> None:
    completed = run_mock_physical_campaign(tmp_path, "PV-03", "zero")

    assert completed.returncode != 0
    assert "PV-03.parallel_plate.fd" in completed.stdout
    assert "E_rel_L2" in completed.stdout or "phi_nLinf" in completed.stdout


def test_campaign_pv04_common_mode_zero_fields_fail_analytical_gates(tmp_path: Path) -> None:
    completed = run_mock_pv04_campaign(tmp_path, "zero")

    assert completed.returncode != 0
    assert "PV-04.rot_fem" in completed.stdout or "PV-04.tet_fem" in completed.stdout
    assert "phi_nLinf" in completed.stdout or "E_rel_L2" in completed.stdout


@pytest.mark.parametrize(
    ("mode", "expected"),
    [
        ("pv04_etheta_sector", ("Etheta_rel_max", "tangential_rel_max")),
        ("pv04_er_sector", ("Er_azimuthal_rel_range",)),
    ],
)
def test_campaign_pv04_azimuth_sector_perturbations_fail(tmp_path: Path, mode: str, expected: tuple[str, ...]) -> None:
    completed = run_mock_pv04_campaign(tmp_path, mode)

    assert completed.returncode != 0
    assert any(metric in completed.stdout for metric in expected)


def test_campaign_pv05_wrong_neumann_sign_convention_fails(tmp_path: Path) -> None:
    completed = run_mock_physical_campaign(tmp_path, "PV-05", "neumann_wrong_sign")

    assert completed.returncode != 0
    assert "recovered_normal_derivative_rel_error" in completed.stdout or "E_rel_L2" in completed.stdout


@pytest.mark.parametrize(
    ("mode", "expected"),
    [
        ("pv06_wrong_bulk", ("phi_nLinf", "E_rel_L2")),
        ("pv06_one_line", ("phi_azimuthal_rel_range", "Er_azimuthal_rel_range", "Etheta_rel_max")),
        ("pv06_one_radius", ("charge_rel_error_radius_2", "charge_radius_consistency")),
        ("pv06_ignored_sign", ("PV-06.floating_q_rot_fd.-Q", "phi_nLinf", "E_rel_L2")),
        ("pv06_tet_nonfinite_fit", ("PV-06.floating_q_tet_fem.+Q", "non-finite")),
        ("pv06_tet_bad_fit", ("PV-06.floating_q_tet_fem.+Q", "floating_fit_residual_max")),
    ],
)
def test_campaign_pv06_negative_controls_fail_expected_gates(tmp_path: Path, mode: str, expected: tuple[str, ...]) -> None:
    completed, output_dir = run_mock_pv06_campaign(tmp_path, mode)
    text = campaign_output_text(completed, output_dir)

    assert completed.returncode != 0
    assert any(item in text for item in expected), text


def test_mandatory_subcase_aggregation_reports_missing_subcase_with_valid_executables(tmp_path: Path) -> None:
    fieldsolver = tmp_path / "fieldsolver.py"
    builder = tmp_path / "builder.py"
    for executable in (fieldsolver, builder):
        executable.write_text("#!/usr/bin/env python3\n", encoding="utf-8")
        executable.chmod(executable.stat().st_mode | stat.S_IXUSR)
    ctx = PhysicalContext(
        output_dir=tmp_path / "aggregation",
        thresholds=load_thresholds(),
        fieldsolver=fieldsolver,
        icarion_main=None,
        builder=builder,
        reference_solver="off",
        preset="release",
        builder_timeout_s=1.0,
        fieldsolver_timeout_s=1.0,
        runtime_timeout_s=1.0,
    )
    results = [
        RunResult("PV-02.rot_fd", tmp_path / "rot_fd.h5", 0.0, {}, PASS),
        RunResult("PV-02.rot_fem", tmp_path / "rot_fem.h5", 0.0, {}, PASS),
    ]

    failures = mandatory_subcase_failures(ctx, ["PV-02"], results)

    assert len(failures) == 1
    assert failures[0].case == "PV-02.tet_fem"
    assert failures[0].reason == "PV-02.tet_fem: mandatory subcase was not produced"


def test_campaign_release_missing_required_backend_subcase_fails(tmp_path: Path) -> None:
    completed = subprocess.run(
        [
            sys.executable,
            str(FIELD_SOLVER_DIR / "run_fieldsolver_physical_validation.py"),
            "--preset",
            "release",
            "--case",
            "PV-02",
            "--fieldsolver",
            str(tmp_path / "missing_fieldsolver"),
            "--builder",
            str(tmp_path / "missing_builder"),
            "--output-dir",
            str(tmp_path / "missing_backend"),
        ],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        env={**os.environ, "PYTHONPATH": str(FIELD_SOLVER_DIR)},
    )

    assert completed.returncode != 0
    assert "PV-02.tet_fem" in completed.stdout


def test_trajectory_hdf5_shape_fixture(tmp_path: Path) -> None:
    path = tmp_path / "traj.h5"
    with h5py.File(path, "w") as handle:
        handle.create_dataset("/trajectory/time", data=np.array([0.0, 1.0]))
        handle.create_dataset("/trajectory/positions", data=np.zeros((2, 1, 3)))
        handle.create_dataset("/trajectory/velocities", data=np.zeros((2, 1, 3)))
        handle.create_dataset("/ions/death_time_s", data=np.array([-1.0]))

    from physical_validation import load_trajectory_hdf5

    data = load_trajectory_hdf5(path)

    assert data.positions.shape == (2, 1, 3)
    assert data.active.tolist() == [[True], [True]]


def write_sampler_field(path: Path, mask: np.ndarray | None = None, bad_axis: bool = False) -> None:
    x = np.array([0.0, 0.5, 2.0])
    y = np.array([0.0, 2.0])
    z = np.array([0.0, 1.0])
    if bad_axis:
        x = np.array([0.0, 0.5, 0.25])
    xx = x[:, None, None]
    yy = y[None, :, None]
    zz = z[None, None, :]
    values = xx + 2.0 * yy + 3.0 * zz
    valid_mask = np.ones(values.shape, dtype=np.uint8) if mask is None else mask
    stored = np.where(valid_mask == 1, values, np.nan)
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as h:
        h.attrs["icarion_artifact_type"] = "field_array"
        h.attrs["field_array_format_version"] = "1.0.0"
        h.attrs["coordinate_system"] = "cartesian"
        h.attrs["axis_order"] = "x,y,z"
        h.attrs["storage_order"] = "C"
        h.attrs["indexing_semantics"] = "field[ix,iy,iz]"
        h.attrs["electric_field_convention"] = "E=-grad(phi)"
        h.attrs["validity_semantics"] = "valid_mask=1:usable;0:invalid"
        h.attrs["invalid_value_semantics"] = "NaN where valid_mask=0"
        h.attrs["units_coordinates"] = "m"
        h.attrs["units_field"] = "V/m"
        h.attrs["units_potential"] = "V"
        for name, axis in (("x", x), ("y", y), ("z", z)):
            ds = h.create_dataset(name, data=axis)
            ds.attrs["units"] = "m"
        for name, component in (("Ex", "x"), ("Ey", "y"), ("Ez", "z")):
            ds = h.create_dataset(name, data=stored)
            ds.attrs["units"] = "V/m"
            ds.attrs["component"] = component
        ds = h.create_dataset("phi", data=stored)
        ds.attrs["units"] = "V"
        h.create_dataset("valid_mask", data=valid_mask)


def test_checked_trilinear_sampler_asymmetric_axes_and_boundaries(tmp_path: Path) -> None:
    path = tmp_path / "field.h5"
    write_sampler_field(path)

    samples = checked_trilinear_sample(path, np.array([[0.25, 1.0, 0.5], [2.0, 2.0, 1.0]]))

    assert samples["phi"][0] == pytest.approx(0.25 + 2.0 + 1.5)
    assert samples["Ex"][1] == pytest.approx(2.0 + 4.0 + 3.0)


def test_checked_potential_gradient_sampler_uses_phi_not_stored_field(tmp_path: Path) -> None:
    path = tmp_path / "potential.h5"
    write_sampler_field(path)

    samples = checked_trilinear_sample(
        path,
        np.array([[0.25, 1.0, 0.5], [2.0, 2.0, 1.0]]),
        field_evaluation_method="trilinear_phi_gradient",
    )

    assert samples["phi"] == pytest.approx([3.75, 9.0])
    assert samples["Ex"] == pytest.approx([-1.0, -1.0])
    assert samples["Ey"] == pytest.approx([-2.0, -2.0])
    assert samples["Ez"] == pytest.approx([-3.0, -3.0])


def test_checked_potential_gradient_requires_all_cell_corners(tmp_path: Path) -> None:
    path = tmp_path / "masked.h5"
    mask = np.ones((3, 2, 2), dtype=np.uint8)
    mask[1, 1, 1] = 0
    write_sampler_field(path, mask=mask)

    with pytest.raises(ValueError, match="invalid masked node"):
        checked_trilinear_sample(
            path,
            np.array([[0.0, 0.0, 0.0]]),
            field_evaluation_method="trilinear_phi_gradient",
        )


def test_checked_potential_gradient_rejects_trigonometric_residue_axis(tmp_path: Path) -> None:
    path = tmp_path / "near_duplicate_axis.h5"
    write_sampler_field(path)
    with h5py.File(path, "r+") as handle:
        del handle["x"]
        dataset = handle.create_dataset("x", data=np.asarray([0.0, 7e-19, 9e-19, 1.1e-18]))
        dataset.attrs["units"] = "m"
        for name in ("Ex", "Ey", "Ez", "phi", "valid_mask"):
            del handle[name]
        shape = (4, 2, 2)
        for name, component in (("Ex", "x"), ("Ey", "y"), ("Ez", "z")):
            values = handle.create_dataset(name, data=np.zeros(shape))
            values.attrs["units"] = "V/m"
            values.attrs["component"] = component
        potential = handle.create_dataset("phi", data=np.zeros(shape))
        potential.attrs["units"] = "V"
        handle.create_dataset("valid_mask", data=np.ones(shape, dtype=np.uint8))

    with pytest.raises(ValueError, match="below the documented minimum"):
        checked_trilinear_sample(
            path,
            np.asarray([[8e-19, 0.5, 0.5]]),
            field_evaluation_method="trilinear_phi_gradient",
        )


def test_controlled_potential_gradient_study_rejects_nonuniform_axis() -> None:
    with pytest.raises(ValueError, match="spacing ratio"):
        validate_potential_gradient_axis(
            np.asarray([0.0, 0.001, 0.00202]),
            "x",
            maximum_spacing_ratio=1.01,
        )


def test_checked_trilinear_sampler_rejects_bad_inputs_and_masked_contributors(tmp_path: Path) -> None:
    bad_axis = tmp_path / "bad_axis.h5"
    write_sampler_field(bad_axis, bad_axis=True)
    with pytest.raises(ValueError, match="strictly increasing"):
        checked_trilinear_sample(bad_axis, np.array([[0.1, 0.1, 0.1]]))

    masked = tmp_path / "masked.h5"
    mask = np.ones((3, 2, 2), dtype=np.uint8)
    mask[1, 1, 1] = 0
    write_sampler_field(masked, mask=mask)
    with pytest.raises(ValueError, match="invalid masked node"):
        checked_trilinear_sample(masked, np.array([[0.75, 1.5, 0.75]]))

    boundary = checked_trilinear_sample(masked, np.array([[0.0, 0.0, 0.0]]))
    assert boundary["phi"][0] == pytest.approx(0.0)

    with pytest.raises(ValueError, match="outside"):
        checked_trilinear_sample(masked, np.array([[3.0, 0.0, 0.0]]))


@pytest.mark.parametrize(
    ("attr", "value", "message"),
    [
        ("axis_order", "z,y,x", "axis_order"),
        ("storage_order", "Fortran", "storage_order"),
        ("electric_field_convention", "E=grad\\(phi\\)", "electric_field_convention"),
    ],
)
def test_checked_trilinear_sampler_rejects_wrong_fieldarray_attrs(tmp_path: Path, attr: str, value: str, message: str) -> None:
    path = tmp_path / "bad_attr.h5"
    write_sampler_field(path)
    with h5py.File(path, "a") as h:
        h.attrs[attr] = value.replace("\\(", "(").replace("\\)", ")")

    with pytest.raises(ValueError, match=message):
        checked_trilinear_sample(path, np.array([[0.25, 1.0, 0.5]]))


def test_checked_trilinear_sampler_rejects_invalid_mask_values_and_finite_invalid_nodes(tmp_path: Path) -> None:
    invalid_mask = tmp_path / "invalid_mask.h5"
    mask = np.ones((3, 2, 2), dtype=np.uint8)
    mask[1, 1, 1] = 2
    write_sampler_field(invalid_mask, mask=mask)
    with pytest.raises(ValueError, match="valid_mask contains values"):
        checked_trilinear_sample(invalid_mask, np.array([[0.25, 1.0, 0.5]]))

    finite_invalid = tmp_path / "finite_invalid.h5"
    mask = np.ones((3, 2, 2), dtype=np.uint8)
    mask[1, 1, 1] = 0
    write_sampler_field(finite_invalid, mask=mask)
    with h5py.File(finite_invalid, "a") as h:
        h["phi"][1, 1, 1] = 1.0
    with pytest.raises(ValueError, match="finite values at invalid nodes"):
        checked_trilinear_sample(finite_invalid, np.array([[0.25, 1.0, 0.5]]))


def test_checked_trilinear_sampler_rejects_missing_required_attrs(tmp_path: Path) -> None:
    path = tmp_path / "missing_attr.h5"
    write_sampler_field(path)
    with h5py.File(path, "a") as h:
        del h.attrs["indexing_semantics"]

    with pytest.raises(ValueError, match="indexing_semantics"):
        checked_trilinear_sample(path, np.array([[0.25, 1.0, 0.5]]))


def write_zero_annular_field(path: Path) -> None:
    x = np.linspace(-0.019, 0.019, 39)
    y = np.linspace(-0.019, 0.019, 39)
    z = np.linspace(0.0, 0.04, 21)
    values = np.zeros((x.size, y.size, z.size), dtype=float)
    mask = np.ones(values.shape, dtype=np.uint8)
    stored = np.where(mask == 1, values, np.nan)
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as h:
        h.attrs["icarion_artifact_type"] = "field_array"
        h.attrs["field_array_format_version"] = "1.0.0"
        h.attrs["coordinate_system"] = "cartesian"
        h.attrs["axis_order"] = "x,y,z"
        h.attrs["storage_order"] = "C"
        h.attrs["indexing_semantics"] = "field[ix,iy,iz]"
        h.attrs["electric_field_convention"] = "E=-grad(phi)"
        h.attrs["validity_semantics"] = "valid_mask=1:usable;0:invalid"
        h.attrs["invalid_value_semantics"] = "NaN where valid_mask=0"
        h.attrs["units_coordinates"] = "m"
        h.attrs["units_field"] = "V/m"
        h.attrs["units_potential"] = "V"
        for name, axis in (("x", x), ("y", y), ("z", z)):
            ds = h.create_dataset(name, data=axis)
            ds.attrs["units"] = "m"
        for name, component in (("Ex", "x"), ("Ey", "y"), ("Ez", "z")):
            ds = h.create_dataset(name, data=stored)
            ds.attrs["units"] = "V/m"
            ds.attrs["component"] = component
        ds = h.create_dataset("phi", data=stored)
        ds.attrs["units"] = "V"
        h.create_dataset("valid_mask", data=mask)


def test_pv03_identical_zero_fields_fail_analytical_gate(tmp_path: Path) -> None:
    zero = tmp_path / "zero.h5"
    write_zero_annular_field(zero)

    cross = common_point_comparison_metrics(zero, zero, annular_point_cloud())
    analytical = coaxial_metrics_from_samples(zero, 0.01, 0.02, 1.0, 0.0, 0.04)
    result = evaluate_limits("PV-03.coaxial.fd", zero, 0.0, analytical, (MetricLimit("phi_nLinf", 0.005), MetricLimit("E_rel_L2", 0.015)))

    assert cross["phi_nLinf"] == pytest.approx(0.0)
    assert cross["E_rel_L2"] == pytest.approx(0.0)
    assert result.status == "FAIL"


def test_pv04_identical_zero_fields_fail_before_common_mode_comparison(tmp_path: Path) -> None:
    rz = tmp_path / "rz_zero.h5"
    tet = tmp_path / "tet_zero.h5"
    write_zero_annular_field(rz)
    write_zero_annular_field(tet)

    cross = common_point_comparison_metrics(tet, rz, annular_point_cloud())
    analytical = coaxial_metrics_from_samples(tet, 0.01, 0.02, 1.0, 0.0, 0.04)
    result = evaluate_limits("PV-04.tet_fem", tet, 0.0, analytical, (MetricLimit("phi_nLinf", 0.01), MetricLimit("E_rel_L2", 0.05)))

    assert cross["phi_nLinf"] == pytest.approx(0.0)
    assert cross["E_rel_L2"] == pytest.approx(0.0)
    assert result.status == "FAIL"
