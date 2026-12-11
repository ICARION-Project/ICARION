# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

FIELD_SOLVER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(FIELD_SOLVER_DIR))

from p2_fem_reference import (  # noqa: E402
    barycentric_coordinates,
    load_gmsh_tet_mesh,
)
from run_p2_b_evidence import (  # noqa: E402
    DECISIONS,
    EZ_PARITY_BARYCENTRIC_MARGIN,
    FUNCTIONAL_CASES,
    PHYSICAL_EXPECTED,
    PV10_REQUIRED_CASES,
    classify,
    functional_physical_rows,
    integrate_python_rk4,
    interior_tet_parity_grids,
    write_reference_cube,
)


def test_rk4_reference_uses_actual_endpoint_times_with_tiny_final_step():
    dt = 2e-10
    times = np.cumsum(np.full(100, dt))
    assert times[-1] < 100 * dt
    times = np.append(times, 100 * dt)
    acceleration = np.array([[1e12, 0., 0.]])
    positions, velocities, _ = integrate_python_rk4(
        np.zeros((1, 3)), np.zeros((1, 3)), dt, 100, 1.,
        lambda p: np.broadcast_to(acceleration, p.shape), sample_times_s=times)
    np.testing.assert_allclose(positions[1:, 0], .5 * times[:, None] ** 2 * acceleration,
                               rtol=1e-13, atol=0)
    np.testing.assert_allclose(velocities[1:, 0], times[:, None] * acceleration,
                               rtol=1e-13, atol=0)
    assert len(positions) == 102


@pytest.mark.parametrize("kind", ["old_horizon", "overshoot", "duplicate", "nan", "missing"])
def test_rk4_reference_rejects_invalid_runtime_timeline(kind):
    dt = 2e-10
    times = np.arange(1, 101) * dt
    if kind == "old_horizon":
        times = np.append(times[:99], np.nextafter(times[98], np.inf))
    elif kind == "overshoot":
        times[-1] += dt
    elif kind == "duplicate":
        times[-1] = times[-2]
    elif kind == "nan":
        times[5] = np.nan
    else:
        times = np.delete(times, 50)
    with pytest.raises(ValueError, match="RK4 sample times"):
        integrate_python_rk4(np.zeros((1, 3)), np.zeros((1, 3)), dt, 100, 1.,
                             np.zeros_like, sample_times_s=times)


def complete_results(status: str = "PASS") -> list[dict[str, object]]:
    return [
        {
            "case": case,
            "status": status,
            "reason": "",
            "metrics": {"finite_metric": 0.0},
            "limits": {"finite_metric": 1.0} if case in PV10_REQUIRED_CASES else {},
        }
        for case in (*FUNCTIONAL_CASES, *PV10_REQUIRED_CASES)
    ]


def test_p2_b_candidate_requires_all_gates_to_pass() -> None:
    assert classify(complete_results()) == DECISIONS[0]


def test_p2_b_physical_failure_is_promising_not_rejected() -> None:
    results = complete_results()
    results.append({
        "case": "P2-B.accuracy.quadrupole_trajectory.level_3",
        "status": "FAIL",
        "reason": "FieldArray trajectory resolution accuracy",
        "metrics": {"normalized_position_max": 0.006},
    })
    assert classify(results) == DECISIONS[1]


def test_pv08_quantitative_resolution_failure_is_promising() -> None:
    results = complete_results()
    results.append({
        "case": "PV-08.tet_fem_refinement",
        "status": "FAIL",
        "reason": "finest-level quantitative resolution",
        "metrics": {"finest_level_release_accuracy_pass": 0.0},
        "limits": {"finest_level_release_accuracy_pass": 1.0},
    })
    assert classify(results) == DECISIONS[1]


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -float("inf")])
def test_pending_quantitative_failure_with_nonfinite_metric_is_rejected(
    value: float,
) -> None:
    results = complete_results()
    results.append({
        "case": "PV-08.tet_fem_refinement",
        "status": "FAIL",
        "reason": "non-finite quantitative result",
        "metrics": {"finest_level_release_accuracy_pass": value},
        "limits": {"finest_level_release_accuracy_pass": 1.0},
    })
    assert classify(results) == DECISIONS[2]


def test_pending_quantitative_failure_with_missing_limited_metric_is_rejected() -> None:
    results = complete_results()
    results.append({
        "case": "PV-08.tet_fem_refinement",
        "status": "FAIL",
        "reason": "missing quantitative result",
        "metrics": {"other": 0.0},
        "limits": {"finest_level_release_accuracy_pass": 1.0},
    })
    assert classify(results) == DECISIONS[2]


@pytest.mark.parametrize("case", PV10_REQUIRED_CASES)
def test_pv10_trajectory_failure_is_rejected(case: str) -> None:
    results = complete_results()
    result = next(item for item in results if item["case"] == case)
    result["status"] = "FAIL"
    assert classify(results) == DECISIONS[2]


@pytest.mark.parametrize("case", PV10_REQUIRED_CASES)
def test_pv10_missing_or_nonfinite_limited_metric_is_rejected(case: str) -> None:
    results = complete_results()
    result = next(item for item in results if item["case"] == case)
    result["metrics"] = {"required_metric": 0.0}
    result["limits"] = {"required_metric": 1.0}
    assert classify(results) != DECISIONS[2]
    result["metrics"] = {}
    assert classify(results) == DECISIONS[2]
    result["metrics"] = {"required_metric": float("nan")}
    assert classify(results) == DECISIONS[2]


def test_default_tolerance_diagnostic_does_not_gate_classifier() -> None:
    results = complete_results()
    results.append({
        "case": "PV-10.default_tolerance_diagnostic",
        "status": "DIAG",
        "reason": "diagnostic only",
        "metrics": {"solver_tolerance": 1e-6},
    })
    assert classify(results) == DECISIONS[0]


def test_arbitrary_pv10_or_accuracy_failure_is_rejected() -> None:
    for case in ("PV-10.other", "P2-B.accuracy.unspecified"):
        results = complete_results()
        results.append({
            "case": case,
            "status": "FAIL",
            "reason": "not an approved accuracy study",
            "metrics": {"error": 1.0},
        })
        assert classify(results) == DECISIONS[2]


@pytest.mark.parametrize(
    "case",
    [
        case for case in FUNCTIONAL_CASES
        if any(token in case for token in (
            "neumann",
            "floating",
            "superposition",
            "runtime_composition",
            "independent",
        ))
    ],
)
def test_functional_contract_failures_are_always_rejected(case: str) -> None:
    results = complete_results()
    next(result for result in results if result["case"] == case)["status"] = "FAIL"
    assert classify(results) == DECISIONS[2]


def test_missing_nonfinite_or_provenance_failure_is_rejected() -> None:
    assert classify(complete_results()[:-1]) == DECISIONS[2]
    nonfinite = complete_results()
    nonfinite[0]["metrics"] = {"finite_metric": float("nan")}
    assert classify(nonfinite) == DECISIONS[2]
    process_failure = complete_results()
    provenance = next(
        result for result in process_failure
        if result["case"] == "P2-B.functional.process_and_provenance"
    )
    provenance["status"] = "FAIL"
    provenance["reason"] = "FieldSolver timed out"
    assert classify(process_failure) == DECISIONS[2]


def test_unclassified_physical_failure_is_rejected() -> None:
    results = complete_results()
    results.append({
        "case": "PV-05.tet_fem",
        "status": "FAIL",
        "reason": "Neumann field failed",
        "metrics": {"E_rel_L2": 1.0},
    })
    assert classify(results) == DECISIONS[2]


def test_reference_cube_uses_ascii_gmsh_2_format(tmp_path: Path) -> None:
    mesh = tmp_path / "cube.msh"
    write_reference_cube(mesh)
    assert mesh.read_bytes().startswith(b"$MeshFormat\n2.2 0 8\n")


def test_ez_parity_grids_are_deterministic_original_tet_interiors(
    tmp_path: Path,
) -> None:
    mesh_path = tmp_path / "cube.msh"
    write_reference_cube(mesh_path)
    mesh = load_gmsh_tet_mesh(mesh_path)

    first = interior_tet_parity_grids(mesh)
    second = interior_tet_parity_grids(mesh)

    assert [grid["tetrahedron_index"] for grid in first] == [
        grid["tetrahedron_index"] for grid in second]
    for lhs, rhs in zip(first, second):
        assert np.array_equal(lhs["points"], rhs["points"])
        indices = np.full(
            lhs["points"].shape[0], lhs["tetrahedron_index"], dtype=np.int64)
        barycentric, _ = barycentric_coordinates(
            lhs["points"], mesh.nodes, mesh.tets, indices)
        assert np.min(barycentric) >= EZ_PARITY_BARYCENTRIC_MARGIN


def test_floating_sign_reversal_uses_mandatory_aggregate_result() -> None:
    def row(
        case: str,
        metrics: dict[str, float],
        status: str = "PASS",
    ) -> dict[str, object]:
        return {
            "case": case,
            "status": status,
            "metrics": metrics,
            "limits": {name: 1.0 for name in metrics},
        }

    signed_metrics = {
        "floating_voltage_abs_error": 0.0,
        "equipotential_range": 0.0,
        "floating_fit_residual_max": 0.0,
        "charge_rel_error_radius_1": 0.0,
        "charge_rel_error_radius_2": 0.0,
        "charge_radius_consistency": 0.0,
    }
    sign_metrics = {
        "phi_sign_reversal_max_abs": 0.0,
        "E_sign_reversal_max_abs": 0.0,
        "charge_sign_reversal_radius_1_abs_C": 0.0,
        "charge_sign_reversal_radius_2_abs_C": 0.0,
        "charge_sign_reversal_consistency_C": 0.0,
    }
    physical = [
        row("PV-01.tet_fem", {
            "phi_nLinf": 0.0,
            "E_rel_L2": 0.0,
            "E_transverse_max_abs": 0.0,
        }),
        row("PV-05.tet_fem", {
            "E_rel_L2": 0.0,
            "recovered_normal_derivative_rel_error": 0.0,
            "sign_reversal_max_abs": 0.0,
        }),
        row("PV-06.floating_q_tet_fem.+Q", signed_metrics),
        row("PV-06.floating_q_tet_fem.-Q", signed_metrics),
        row("PV-06.floating_q_tet_fem", sign_metrics),
        row("PV-07.tet_fem", {}),
        row("PV-07.runtime_composition", {}),
    ]

    results = functional_physical_rows(physical)
    sign = next(
        result for result in results
        if result["case"] == "P2-B.functional.floating_sign_reversal")

    assert sign["status"] == "PASS"
    assert not any("sign_reversal_diagnostic" in case for case in PHYSICAL_EXPECTED)
