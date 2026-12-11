# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

import csv
import math
import os
import stat
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

FIELD_SOLVER_DIR = Path(__file__).resolve().parents[1]
ROOT = FIELD_SOLVER_DIR.parents[2]
sys.path.insert(0, str(FIELD_SOLVER_DIR))
sys.path.insert(0, str(ROOT / "tools"))

from convert_field_array_format import inspect as inspect_field_array  # noqa: E402
from convert_field_array_format import legacy_to_v1  # noqa: E402
from fieldsolver_validation import (  # noqa: E402
    DIAG,
    FAIL,
    PASS,
    RELEASE_GATE_POLICY,
    MetricLimit,
    RunResult,
    diagnostic_result,
    evaluate_convergence,
    evaluate_limits,
    final_status,
)
from run_fieldsolver_v12_campaign import load_field_array  # noqa: E402
from run_fieldsolver_v12_smoke import load_field_array as load_smoke_field_array  # noqa: E402


def write_v1_field(
    path: Path,
    values: np.ndarray,
    valid_mask: np.ndarray | None = None,
    invalid_nodes_nan: bool = True,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as handle:
        handle.attrs["icarion_artifact_type"] = "field_array"
        handle.attrs["field_array_format_version"] = "1.0.0"
        handle.attrs["coordinate_system"] = "cartesian"
        handle.attrs["axis_order"] = "x,y,z"
        handle.attrs["storage_order"] = "C"
        handle.attrs["indexing_semantics"] = "field[ix,iy,iz]"
        handle.attrs["electric_field_convention"] = "E=-grad(phi)"
        handle.attrs["validity_semantics"] = "valid_mask=1:usable;0:invalid"
        handle.attrs["invalid_value_semantics"] = "NaN where valid_mask=0"
        handle.attrs["units_coordinates"] = "m"
        handle.attrs["units_field"] = "V/m"
        handle.attrs["units_potential"] = "V"
        handle.attrs["icarion_version"] = "test"
        handle.attrs["git_hash"] = "test"
        for name, data in (
            ("x", np.array([0.0, 1.0])),
            ("y", np.array([0.0, 1.0, 2.0])),
            ("z", np.array([0.0, 1.0, 2.0, 3.0])),
        ):
            dset = handle.create_dataset(name, data=data)
            dset.attrs["units"] = "m"
        mask = np.ones(values.shape, dtype=np.uint8) if valid_mask is None else valid_mask
        invalid = mask == 0
        ex_values = values.copy()
        ey_values = np.zeros_like(values)
        ez_values = np.zeros_like(values)
        phi_values = np.zeros_like(values)
        if invalid_nodes_nan:
            ex_values[invalid] = np.nan
            ey_values[invalid] = np.nan
            ez_values[invalid] = np.nan
            phi_values[invalid] = np.nan
        for name, data, units, component in (
            ("Ex", ex_values, "V/m", "x"),
            ("Ey", ey_values, "V/m", "y"),
            ("Ez", ez_values, "V/m", "z"),
        ):
            dset = handle.create_dataset(name, data=data)
            dset.attrs["units"] = units
            dset.attrs["component"] = component
        phi = handle.create_dataset("phi", data=phi_values)
        phi.attrs["units"] = "V"
        handle.create_dataset("valid_mask", data=mask)


def test_python_loader_reads_v1_semantic_layout(tmp_path: Path) -> None:
    values = np.zeros((2, 3, 4), dtype=float)
    values[1, 2, 3] = 123.0
    path = tmp_path / "v1.h5"
    write_v1_field(path, values)

    _x, _y, _z, ex, _ey, _ez, _phi = load_field_array(path)

    assert ex.shape == (2, 3, 4)
    assert ex[1, 2, 3] == 123.0


def test_python_loader_keeps_legacy_reconstruction(tmp_path: Path) -> None:
    path = tmp_path / "legacy.h5"
    with h5py.File(path, "w") as handle:
        handle.create_dataset("x", data=np.array([0.0, 1.0]))
        handle.create_dataset("y", data=np.array([0.0, 1.0, 2.0]))
        handle.create_dataset("z", data=np.array([0.0, 1.0, 2.0, 3.0]))
        legacy = np.arange(24, dtype=float).reshape((2, 3, 4), order="F")
        for name in ("Ex", "Ey", "Ez", "phi"):
            handle.create_dataset(name, data=legacy)

    _x, _y, _z, ex, _ey, _ez, _phi = load_field_array(path)

    assert ex[1, 2, 3] == np.ravel(np.array(h5py.File(path, "r")["Ex"]), order="C").reshape((2, 3, 4), order="F")[1, 2, 3]


def test_campaign_and_smoke_loaders_share_legacy_reconstruction(tmp_path: Path) -> None:
    path = tmp_path / "legacy_asymmetric.h5"
    with h5py.File(path, "w") as handle:
        handle.create_dataset("x", data=np.array([0.0, 1.0]))
        handle.create_dataset("y", data=np.array([0.0, 1.0, 2.0]))
        handle.create_dataset("z", data=np.array([0.0, 1.0, 2.0, 3.0]))
        legacy = np.arange(24, dtype=float).reshape((2, 3, 4))
        for name in ("Ex", "Ey", "Ez", "phi"):
            handle.create_dataset(name, data=legacy)

    expected = np.ravel(np.array(h5py.File(path, "r")["Ex"]), order="C").reshape((2, 3, 4), order="F")
    assert expected[1, 1, 2] != np.array(h5py.File(path, "r")["Ex"])[1, 1, 2]
    assert load_field_array(path)[3][1, 2, 3] == expected[1, 2, 3]
    assert load_smoke_field_array(path)[3][1, 2, 3] == expected[1, 2, 3]


def test_python_loader_rejects_unsupported_version(tmp_path: Path) -> None:
    values = np.zeros((2, 3, 4), dtype=float)
    path = tmp_path / "future.h5"
    write_v1_field(path, values)
    with h5py.File(path, "a") as handle:
        handle.attrs["field_array_format_version"] = "9.0.0"

    with pytest.raises(ValueError, match="unsupported field_array_format_version"):
        load_field_array(path)


def test_python_loader_allows_mask_zero_nan_but_rejects_valid_nan(tmp_path: Path) -> None:
    values = np.zeros((2, 3, 4), dtype=float)
    values[1, 2, 3] = np.nan
    mask = np.ones((2, 3, 4), dtype=np.uint8)
    mask[1, 2, 3] = 0
    path = tmp_path / "masked.h5"
    write_v1_field(path, values, mask)

    _x, _y, _z, ex, _ey, _ez, _phi = load_field_array(path, require_all_valid=False)
    assert ex[1, 2, 3] == 0.0

    with pytest.raises(ValueError, match="invalid masked nodes"):
        load_field_array(path)

    mask[1, 2, 3] = 1
    write_v1_field(path, values, mask)
    with pytest.raises(ValueError, match="non-finite values at valid nodes"):
        load_field_array(path)


def test_python_loader_rejects_wrong_v1_mask_semantics(tmp_path: Path) -> None:
    values = np.zeros((2, 3, 4), dtype=float)
    path = tmp_path / "wrong_semantics.h5"
    write_v1_field(path, values)
    with h5py.File(path, "a") as handle:
        handle.attrs["validity_semantics"] = "valid_mask=0:usable;1:invalid"

    with pytest.raises(ValueError, match="validity_semantics"):
        load_field_array(path)


@pytest.mark.parametrize(
    ("attribute", "bad_value"),
    [
        ("axis_order", "z,y,x"),
        ("storage_order", "Fortran"),
        ("indexing_semantics", "field[iz,iy,ix]"),
        ("electric_field_convention", "E=grad(phi)"),
        ("coordinate_system", "cylindrical"),
    ],
)
def test_python_loader_rejects_wrong_v1_semantics(tmp_path: Path, attribute: str, bad_value: str) -> None:
    values = np.zeros((2, 3, 4), dtype=float)
    path = tmp_path / f"wrong_{attribute}.h5"
    write_v1_field(path, values)
    with h5py.File(path, "a") as handle:
        handle.attrs[attribute] = bad_value

    with pytest.raises(ValueError, match=attribute):
        load_field_array(path)


def test_python_loader_rejects_finite_invalid_v1_nodes(tmp_path: Path) -> None:
    values = np.zeros((2, 3, 4), dtype=float)
    mask = np.ones((2, 3, 4), dtype=np.uint8)
    mask[1, 2, 3] = 0
    path = tmp_path / "finite_invalid.h5"
    write_v1_field(path, values, mask, invalid_nodes_nan=False)

    with pytest.raises(ValueError, match="finite values at invalid nodes"):
        load_field_array(path, require_all_valid=False)


def write_attribute_free_legacy_field(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as handle:
        handle.create_dataset("x", data=np.array([0.0, 1.0]))
        handle.create_dataset("y", data=np.array([0.0, 1.0, 2.0]))
        handle.create_dataset("z", data=np.array([0.0, 1.0, 2.0, 3.0]))
        values = np.arange(24, dtype=float).reshape((2, 3, 4))
        for name in ("Ex", "Ey", "Ez", "phi"):
            handle.create_dataset(name, data=values)


def test_converter_inspects_attribute_free_legacy_file(tmp_path: Path) -> None:
    path = tmp_path / "legacy_no_attrs.h5"
    write_attribute_free_legacy_field(path)

    report = inspect_field_array(path)

    assert "legacy-unversioned" in report
    assert "SI units assumed" in report


def test_converter_converts_legacy_to_v1_direct_xyz_layout(tmp_path: Path) -> None:
    legacy = tmp_path / "legacy.h5"
    converted = tmp_path / "converted.h5"
    write_attribute_free_legacy_field(legacy)

    legacy_to_v1(legacy, converted, overwrite=False)

    report = inspect_field_array(converted)
    assert "v1.0.0" in report
    with h5py.File(converted, "r") as handle:
        assert handle.attrs["storage_order"] == "C"
        assert handle.attrs["indexing_semantics"] == "field[ix,iy,iz]"
        ex = np.array(handle["Ex"], dtype=float)
    expected = np.arange(24, dtype=float).reshape((2, 3, 4)).ravel(order="C").reshape((2, 3, 4), order="F")
    assert ex[1, 2, 3] == expected[1, 2, 3]


def test_converter_rejects_unsupported_explicit_version(tmp_path: Path) -> None:
    values = np.zeros((2, 3, 4), dtype=float)
    path = tmp_path / "future.h5"
    write_v1_field(path, values)
    with h5py.File(path, "a") as handle:
        handle.attrs["field_array_format_version"] = "2.0.0"

    with pytest.raises(ValueError, match="unsupported explicit field_array_format_version"):
        inspect_field_array(path)


def test_limit_is_inclusive_at_boundary(tmp_path: Path) -> None:
    result = evaluate_limits("case", tmp_path / "out.h5", 0.0, {"phi_max_abs": 1e-6}, (MetricLimit("phi_max_abs", 1e-6),))

    assert result.status == PASS
    assert result.reason == ""


def test_limit_failure_reports_metric_value_and_limit(tmp_path: Path) -> None:
    result = evaluate_limits("plate_case", tmp_path / "out.h5", 0.0, {"phi_max_abs": 1.1e-6}, (MetricLimit("phi_max_abs", 1e-6),))

    assert result.status == FAIL
    assert "plate_case" in result.reason
    assert "phi_max_abs=1.100e-06" in result.reason
    assert "limit 1.000e-06" in result.reason


def test_min_comparator_accepts_values_at_or_above_limit(tmp_path: Path) -> None:
    result = evaluate_limits("order_case", tmp_path / "out.h5", 0.0, {"observed_order": 2.0}, (MetricLimit("observed_order", 1.3, "min"),))

    assert result.status == PASS
    assert result.reason == ""


def test_min_comparator_rejects_values_below_limit(tmp_path: Path) -> None:
    result = evaluate_limits("order_case", tmp_path / "out.h5", 0.0, {"observed_order": 0.2}, (MetricLimit("observed_order", 1.3, "min"),))

    assert result.status == FAIL
    assert "below minimum" in result.reason


def test_max_comparator_behavior_is_unchanged(tmp_path: Path) -> None:
    result = evaluate_limits("plate_case", tmp_path / "out.h5", 0.0, {"phi_max_abs": 1.1e-6}, (MetricLimit("phi_max_abs", 1e-6, "max"),))

    assert result.status == FAIL
    assert "exceeds limit" in result.reason


def test_equal_comparator_requires_exact_value(tmp_path: Path) -> None:
    passing = evaluate_limits("count_case", tmp_path / "ok.json", 0.0, {"subcase_count": 3.0}, (MetricLimit("subcase_count", 3.0, "equal"),))
    failing = evaluate_limits("count_case", tmp_path / "bad.json", 0.0, {"subcase_count": 2.0}, (MetricLimit("subcase_count", 3.0, "equal"),))

    assert passing.status == PASS
    assert failing.status == FAIL
    assert "does not equal" in failing.reason


@pytest.mark.parametrize("observed", [math.nan, math.inf, -math.inf])
def test_non_finite_metric_fails(tmp_path: Path, observed: float) -> None:
    result = evaluate_limits("bad_case", tmp_path / "out.h5", 0.0, {"phi_max_abs": observed}, (MetricLimit("phi_max_abs", 1e-6),))

    assert result.status == FAIL
    assert "bad_case" in result.reason
    assert "phi_max_abs" in result.reason
    assert "non-finite" in result.reason


def test_convergence_improvement_passes(tmp_path: Path) -> None:
    levels = {
        "coarse": RunResult("coarse", tmp_path / "c.h5", 0.0, {"phi_rel_rms": 0.3, "Ex_rel_rms": 0.4}, PASS),
        "base": RunResult("base", tmp_path / "b.h5", 0.0, {"phi_rel_rms": 0.2, "Ex_rel_rms": 0.3}, PASS),
        "fine": RunResult("fine", tmp_path / "f.h5", 0.0, {"phi_rel_rms": 0.1, "Ex_rel_rms": 0.2}, PASS),
    }

    assert evaluate_convergence("fd", levels, RELEASE_GATE_POLICY).status == PASS


def test_flat_or_worsening_convergence_fails(tmp_path: Path) -> None:
    levels = {
        "coarse": RunResult("coarse", tmp_path / "c.h5", 0.0, {"phi_rel_rms": 0.3, "Ex_rel_rms": 0.4}, PASS),
        "base": RunResult("base", tmp_path / "b.h5", 0.0, {"phi_rel_rms": 0.35, "Ex_rel_rms": 0.4}, PASS),
        "fine": RunResult("fine", tmp_path / "f.h5", 0.0, {"phi_rel_rms": 0.3, "Ex_rel_rms": 0.5}, PASS),
    }

    result = evaluate_convergence("fd", levels, RELEASE_GATE_POLICY)

    assert result.status == FAIL
    assert "fine=" in result.reason
    assert "base=" in result.reason


def test_diagnostic_result_does_not_affect_final_status(tmp_path: Path) -> None:
    results = [
        RunResult("gated", tmp_path / "g.h5", 0.0, {"phi_max_abs": 0.0}, PASS),
        diagnostic_result("diag", tmp_path / "d.h5", 0.0, {"phi_max_abs": 99.0}, "informational only"),
    ]

    exit_code, message = final_status(results)

    assert exit_code == 0
    assert "PASS (1 gated checks, 1 diagnostics)" in message
    assert results[1].status == DIAG


def test_zero_gated_results_fail(tmp_path: Path) -> None:
    exit_code, message = final_status([diagnostic_result("diag", tmp_path / "d.h5", 0.0, {"phi_max_abs": 0.0})])

    assert exit_code == 1
    assert message == "FieldSolver validation: FAIL (no gated checks were executed)"


def write_mock_solver(tmp_path: Path, body: str) -> Path:
    script = tmp_path / "mock_fieldsolver.py"
    script.write_text(
        f"""#!/usr/bin/env python3
import argparse
import json
from pathlib import Path

import h5py
import numpy as np


parser = argparse.ArgumentParser()
parser.add_argument("--config", required=True)
args = parser.parse_args()

with open(args.config, "r", encoding="utf-8") as handle:
    config = json.load(handle)

output_spec = config["fieldsolver"]["outputs"][0]
grid = output_spec["grid"]
x = np.asarray(grid["x_m"], dtype=float)
y = np.asarray(grid["y_m"], dtype=float)
z = np.asarray(grid["z_m"], dtype=float)
shape = (x.size, y.size, z.size)
path = Path(output_spec["path"])
{body}
""",
        encoding="utf-8",
    )
    script.chmod(script.stat().st_mode | stat.S_IXUSR)
    return script


@pytest.fixture()
def zero_field_solver(tmp_path: Path) -> Path:
    return write_mock_solver(
        tmp_path,
        """
path.parent.mkdir(parents=True, exist_ok=True)
with h5py.File(path, "w") as handle:
    handle.create_dataset("x", data=x)
    handle.create_dataset("y", data=y)
    handle.create_dataset("z", data=z)
    for name in ("Ex", "Ey", "Ez", "phi"):
        handle.create_dataset(name, data=np.zeros(shape, dtype=float))
""",
    )


@pytest.fixture()
def nan_field_solver(tmp_path: Path) -> Path:
    return write_mock_solver(
        tmp_path,
        """
path.parent.mkdir(parents=True, exist_ok=True)
with h5py.File(path, "w") as handle:
    handle.create_dataset("x", data=x)
    handle.create_dataset("y", data=y)
    handle.create_dataset("z", data=z)
    for name in ("Ex", "Ey", "Ez", "phi"):
        handle.create_dataset(name, data=np.full(shape, np.nan, dtype=float))
""",
    )


@pytest.fixture()
def no_output_solver(tmp_path: Path) -> Path:
    return write_mock_solver(tmp_path, "\n# Deliberately exit successfully without writing path.\n")


def run_analytic_campaign(tmp_path: Path, solver: Path) -> subprocess.CompletedProcess[str]:
    run_dir = tmp_path / "campaign"
    return subprocess.run(
        [
            sys.executable,
            str(FIELD_SOLVER_DIR / "run_fieldsolver_v12_campaign.py"),
            "--fieldsolver",
            str(solver),
            "--output-dir",
            str(run_dir),
            "--preset",
            "smoke",
            "--skip-convergence",
            "--skip-backend-comparison",
        ],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        env={**os.environ, "PYTHONPATH": str(FIELD_SOLVER_DIR)},
    )


def test_campaign_rejects_successful_zero_field_mock(tmp_path: Path, zero_field_solver: Path) -> None:
    run_dir = tmp_path / "campaign"
    completed = run_analytic_campaign(tmp_path, zero_field_solver)

    assert completed.returncode == 1
    assert "FAIL" in completed.stdout
    assert "FieldSolver validation: FAIL" in completed.stdout

    summary = run_dir / "summary.csv"
    rows = list(csv.DictReader(summary.open("r", encoding="utf-8")))
    failed_rows = [row for row in rows if row["status"] == FAIL]
    plate_row = next(row for row in rows if row["case"] == "analytic_fd")

    assert failed_rows
    assert float(plate_row["phi_max_abs"]) > 0.1
    assert "ez_max_abs" in plate_row["reason"]
    assert "phi_max_abs" in plate_row["limits"]
    assert "ez_max_abs" in plate_row["limits"]


def test_campaign_rejects_successful_nan_field_mock(tmp_path: Path, nan_field_solver: Path) -> None:
    completed = run_analytic_campaign(tmp_path, nan_field_solver)

    assert completed.returncode == 1
    assert "FAIL" in completed.stdout
    assert "contains non-finite values" in completed.stdout


def test_campaign_rejects_successful_no_output_mock(tmp_path: Path, no_output_solver: Path) -> None:
    completed = run_analytic_campaign(tmp_path, no_output_solver)

    assert completed.returncode == 1
    assert "FAIL" in completed.stdout
    assert "did not create expected output" in completed.stdout
