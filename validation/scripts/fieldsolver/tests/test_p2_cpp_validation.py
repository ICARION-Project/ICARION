# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

import math
import sys
from pathlib import Path

FIELD_SOLVER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(FIELD_SOLVER_DIR))

from run_p2_cpp_validation import (  # noqa: E402
    DECISIONS,
    PROMOTION_REQUIREMENTS,
    classify,
    pv04_limits,
)


def candidate_rows() -> list[dict[str, object]]:
    return [
        {
            "case": case,
            "metric": metric,
            "value": 0.0,
            "comparator": "max",
            "limit": 1.0,
            "status": "PASS",
        }
        for case, metrics in PROMOTION_REQUIREMENTS
        for metric in metrics
    ]


def replace_metric(
    rows: list[dict[str, object]],
    case: str,
    metric: str,
    *,
    value: float | None = None,
    status: str | None = None,
) -> None:
    row = next(
        item for item in rows
        if item["case"] == case and item["metric"] == metric)
    if value is not None:
        row["value"] = value
    if status is not None:
        row["status"] = status


def test_pv04_limits_are_resolved_from_accepted_contract() -> None:
    assert pv04_limits() == {
        "rz_phi_nLinf": ("max", 0.01),
        "rz_E_rel_L2": ("max", 0.03),
    }


def test_candidate_requires_rz_potential_and_field() -> None:
    for metric in ("rz_phi_nLinf", "rz_E_rel_L2"):
        rows = candidate_rows()
        replace_metric(
            rows, "annular.1p00mm.physical", metric,
            value=10.0, status="FAIL")
        assert classify(rows) != DECISIONS[0]


def test_candidate_requires_perturbed_asymmetry_range() -> None:
    for metric, value in (
        ("asymmetry_retention_ratio_min", 0.89),
        ("asymmetry_retention_ratio_max", 1.11),
    ):
        rows = candidate_rows()
        replace_metric(
            rows, "quadrupole.perturbed.physical", metric,
            value=value, status="FAIL")
        assert classify(rows) != DECISIONS[0]


def test_candidate_rejects_missing_required_metrics() -> None:
    for case, metric in (
        ("annular.1p00mm.physical", "rz_E_rel_L2"),
        ("quadrupole.symmetric.physical", "central_unwanted_dipole"),
    ):
        rows = [
            row for row in candidate_rows()
            if not (row["case"] == case and row["metric"] == metric)
        ]
        assert classify(rows) != DECISIONS[0]


def test_candidate_rejects_non_finite_required_metrics() -> None:
    for value in (math.nan, math.inf, -math.inf):
        rows = candidate_rows()
        replace_metric(
            rows, "quadrupole.symmetric.physical",
            "quadrupole_field_symmetry_linf", value=value)
        assert classify(rows) != DECISIONS[0]


def test_catastrophic_rz_and_quadrupole_block_good_analytical_case() -> None:
    rows = candidate_rows()
    for case, metric in (
        ("annular.1p00mm.physical", "rz_phi_nLinf"),
        ("annular.1p00mm.physical", "rz_E_rel_L2"),
        ("quadrupole.perturbed.physical", "asymmetry_retention_ratio_max"),
        ("quadrupole.symmetric.physical", "central_dipole_vs_p1_ratio"),
    ):
        replace_metric(rows, case, metric, value=1e9, status="FAIL")
    assert classify(rows) != DECISIONS[0]


def test_relative_source_path_can_be_normalized() -> None:
    source = Path("validation/runs/4B2_final_correction_release").resolve()
    assert source.is_absolute()
    assert source.relative_to(Path.cwd()) == Path(
        "validation/runs/4B2_final_correction_release")
