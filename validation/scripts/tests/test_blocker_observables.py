# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""First-passage regression tests; no velocity-based arrival extrapolation."""

import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[3]


def module():
    path = ROOT / "validation/scripts/physics/validate_multi_event_mode.py"
    spec = importlib.util.spec_from_file_location("blocker_multi_event", path)
    result = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = result
    spec.loader.exec_module(result)
    return result


def test_first_passage_not_domain_length_over_velocity(tmp_path):
    path = tmp_path / "trajectory.h5"
    with h5py.File(path, "w") as f:
        f["metadata/completion/success"] = 1
        f["trajectory/positions"] = np.array([[[0., 0., .001]], [[0., 0., .021]]])
        f["trajectory/time_per_ion"] = np.array([[1e-6], [21e-6]])
        f["trajectory/velocities"] = np.array([[[0., 0., 1000.]], [[0., 0., 1000.]]])
        for axis in "xyz":
            f[f"ions/initial_pos_{axis}"] = [0.]
        f["ions/birth_time_s"] = [0.]
        f["ions/death_time_s"] = [21e-6]
        f["domains/domain_0/geometry/origin_m"] = [0., 0., -.02]
        f["domains/domain_0/geometry/length_m"] = .04
        f["domains/domain_0/geometry/radius_m"] = .01
    _, _, median, evidence = module().analyze_transport(path, 0., .02)
    assert median == pytest.approx(20e-6, rel=1e-14)
    assert median != pytest.approx(.04 / 1000.)
    assert evidence["observed"] == 1
    assert evidence["max_bracket_s"] == pytest.approx(20e-6)


def test_no_passage_radial_loss_and_post_death_samples_are_not_arrivals():
    positions = np.zeros((3, 4, 3))
    positions[:, :, 2] = np.array([[.01, .005, .01, .01],
                                  [.025, .01, .025, .025],
                                  [.03, .015, .03, .03]])
    positions[:, 2, 0] = [.005, .02, .02]
    times = np.repeat(np.array([[10e-6], [25e-6], [30e-6]]), 4, axis=1)
    arrival, bracket = module().first_forward_passages(
        positions, times, np.zeros((4, 3)), np.zeros(4),
        np.array([-1., -1., 25e-6, 15e-6]), [0., 0., -.02], .04, .01)
    assert arrival[0] == pytest.approx(20e-6)
    assert np.isnan(arrival[1:]).all()
    assert bracket[0] == pytest.approx([10e-6, 25e-6])


def test_first_step_and_first_forward_crossing_only():
    positions = np.zeros((3, 1, 3))
    positions[:, 0, 2] = [.03, .01, .04]
    arrival, bracket = module().first_forward_passages(
        positions, np.array([[3.], [4.], [5.]]), np.zeros((1, 3)),
        np.zeros(1), np.array([-1.]), [0., 0., -.02], .04, .01)
    assert arrival[0] == pytest.approx(2.)
    assert bracket[0] == pytest.approx([0., 3.])


def test_terminal_endpoint_uses_per_ion_clock_not_later_frame_time():
    positions = np.array([[[0., 0., .01]], [[0., 0., .02]], [[0., 0., .02]]])
    arrival, _ = module().first_forward_passages(
        positions, np.array([[10e-6], [20e-6], [20e-6]]), np.zeros((1, 3)),
        np.zeros(1), np.array([20e-6]), [0., 0., -.02], .04, .01)
    assert arrival[0] == pytest.approx(20e-6)


@pytest.mark.parametrize("mutation", ["clocks", "birth", "outside", "nonfinite"])
def test_malformed_passage_evidence_rejected(mutation):
    positions = np.zeros((2, 1, 3))
    clocks, birth, initial = np.array([[1.], [2.]]), np.zeros(1), np.zeros((1, 3))
    if mutation == "clocks":
        clocks[1] = 0.
    elif mutation == "birth":
        birth[0] = 1.
    elif mutation == "outside":
        initial[0, 0] = 1.
    else:
        positions[0, 0, 0] = np.nan
    with pytest.raises(ValueError):
        module().first_forward_passages(positions, clocks, initial, birth,
            np.array([-1.]), [0., 0., -.02], .04, .01)


def test_minimal_output_cannot_reconstruct_first_passage(tmp_path):
    path = tmp_path / "minimal.h5"
    with h5py.File(path, "w") as f:
        f["analysis/minimal_transport/final_vel_z"] = [1000.]
    with pytest.raises(ValueError, match="minimal output is insufficient"):
        module().analyze_transport(path, 0., .02)


def test_spacecharge_inventory_names_match_historical_physical_populations():
    paths = sorted((ROOT / "validation/configs/physics/spacecharge").glob("ims*.json"))
    counts = []
    for path in paths:
        config = json.loads(path.read_text())
        count = sum(s["count"] for s in config["ions"]["species"])
        assert path.stem.endswith(f"N{count}")
        assert Path(config["output"]["trajectory_file"]).stem == path.stem
        assert "space_charge_model" not in config["physics"]
        counts.append(count)
    assert sorted(counts) == [15000, 15000, 50000, 50000]
    scope = json.loads((ROOT / "validation/audits/v1.2/B1_FINAL_SCOPE.json").read_text())
    expected = next(g for g in scope["groups"] if g["case_identifier"] == "spacecharge_ims")
    assert {Path(c).name for c in expected["cases"]} == {p.name for p in paths}


def test_ladder_uses_declared_single_event_reference_not_primary_dt(tmp_path, monkeypatch):
    m = module()
    args = SimpleNamespace(convergence_dt_values="1e-9,4e-9", convergence_reference_dt=1e-9,
                           convergence_recommended_max_events=4)
    def run(*values, **kwargs):
        return 0, .1, str(kwargs["dt_override"])
    monkeypatch.setattr(m, "run_case", run)
    monkeypatch.setattr(m, "to_case_result", lambda name, rc, elapsed, output, *a: SimpleNamespace(
        status="PASS", median_arrival_s=10e-6 if float(output) == 1e-9 else 12e-6,
        active_fraction=1., note="fixture"))
    points, note = m.build_convergence_points(args, tmp_path / "input.json")
    assert note == "ok" and len(points) == 4
    for point in points:
        assert point.rel_err_vs_ref == pytest.approx(0. if point.dt_s == 1e-9 else .2)


@pytest.mark.parametrize("mutation", ["valid", "valid_nan", "masked_finite", "zero", "bad_mask"])
def test_twims_phase_validation_preserves_masked_conductors(tmp_path, mutation):
    path = ROOT / "validation/scripts/physics/validate_twims_fieldsolver_example.py"
    spec = importlib.util.spec_from_file_location("twims_mask_control", path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    field = tmp_path / "phase.h5"
    with h5py.File(field, "w") as f:
        f["valid_mask"] = np.array([1, 0] if mutation != "bad_mask" else [2, 0], dtype=np.uint8)
        for key in ["Ex", "Ey", "Ez", "phi"]:
            values = [1., np.nan]
            if mutation == "valid_nan": values[0] = np.nan
            if mutation == "masked_finite": values[1] = 0.
            if mutation == "zero": values[0] = 0.
            f[key] = values
    if mutation == "valid":
        m.validate_phase_map(field)
    else:
        with pytest.raises(ValueError): m.validate_phase_map(field)
