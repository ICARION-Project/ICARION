# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Regression controls for the post-integration validation contract repairs."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[3]


def load(relative):
    spec = importlib.util.spec_from_file_location(Path(relative).stem, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("key", ["species_database", "species_database_path"])
def test_orbitrap_resolves_database_mass_and_harmonic_frequency(tmp_path, monkeypatch, key):
    module = load("validation/scripts/instrumentation/orbitrap/analyze_orbitrap_frequency.py")
    source = ROOT / "validation/configs/instruments/orbitrap/orbitrap_H3O+_V3500.00_collisionless.json"
    config = json.loads(source.read_text())
    config.pop("species_database_path", None)
    config[key] = "species.json"
    (tmp_path / "species.json").write_text(json.dumps({"species": {"H3O+": {"mass_amu": 19.02, "charge": 1}}}))
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    geometry = config["domains"][0]["geometry"]
    reference, _ = module.calculate_theoretical_frequency(19.02, 1, 3500.,
        geometry["radius_char_m"], geometry["radius_in_m"], geometry["radius_out_m"])
    times = np.arange(4096) / (reference * 64)
    positions = np.zeros((len(times), 1, 3))
    positions[:, 0, 2] = 1e-3 * np.sin(2 * np.pi * reference * times)
    trajectory = tmp_path / "trajectory.h5"
    with h5py.File(trajectory, "w") as handle:
        handle["trajectory/positions"] = positions
        handle["trajectory/time"] = times
        handle["trajectory/species_ids"] = np.array([b"H3O+"])
    monkeypatch.chdir(tmp_path.parent)
    result = module.analyze_trajectory(trajectory, config_path=path)[0]
    assert result["mass_u"] == 19.02
    assert result["f_theory_Hz"] == reference
    # Exactly 64 synthetic cycles on the FFT grid: one frequency bin is 1/64.
    assert result["f_measured_Hz"] == pytest.approx(reference, rel=1 / 64)


@pytest.mark.parametrize("mass", [None, 0., -1., float("nan"), float("inf"), True, "19.02"])
def test_orbitrap_rejects_missing_or_invalid_mass(mass):
    module = load("validation/scripts/instrumentation/orbitrap/analyze_orbitrap_frequency.py")
    entry = {} if mass is None else {"mass_amu": mass}
    with pytest.raises(ValueError, match="mass"):
        module._resolve_species_metadata({"species_id": "H3O+"}, {"H3O+": entry})


@pytest.mark.parametrize("mutation", ["valid", "missing", "negative", "incomplete", "mode"])
def test_multi_event_requires_actual_complete_runtime_counters(tmp_path, monkeypatch, mutation):
    module = load("validation/scripts/physics/validate_multi_event_mode.py")
    values = dict(collision_events="21", collision_substeps="80",
                  collision_multi_event_mode="true", collision_monitor_complete="true")
    if mutation == "missing":
        del values["collision_substeps"]
    elif mutation == "negative":
        values["collision_events"] = "-1"
    elif mutation == "incomplete":
        values["collision_monitor_complete"] = "false"
    elif mutation == "mode":
        values["collision_multi_event_mode"] = "unknown"
    monkeypatch.setattr(module, "analyze_transport", lambda *a: (1., 10., 1e-3, {}))
    output = "ICARION_RESULT " + " ".join(f"{k}={v}" for k, v in values.items())
    args = SimpleNamespace(field_v_m=1000., arrival_tol_frac=.02)
    case = module.to_case_result("fixture", 0, .1, output, tmp_path / "out.h5", tmp_path / "out.log", args)
    assert case.status == ("PASS" if mutation == "valid" else "FAIL")
    if mutation == "valid":
        assert case.collision_events == 21 and case.collision_substeps == 80


def test_twims_generator_external_path_and_mask_clearance(tmp_path):
    output = tmp_path / "external output with spaces"
    process = subprocess.run([sys.executable, str(ROOT / "tools/generate_twims_ring_array_example.py"),
                              "--output-dir", str(output)], capture_output=True, text=True, check=True)
    config_path = Path(process.stdout.strip())
    module = load("validation/scripts/physics/validate_twims_fieldsolver_example.py")
    config, phases = module.validate_output_scope(config_path, output, 8)
    assert config["output"]["folder"] == str(output)
    for path in phases:
        solve = json.loads(path.read_text())["fieldsolver"]
        grid = solve["outputs"][0]["grid"]
        assert len(grid["x_m"]) == 81
        spacing = grid["x_m"][1] - grid["x_m"][0]
        aperture = min(e["r_min_m"] for e in solve["geometry"]["embedded_electrodes"])
        assert 2 * np.sqrt(2) * spacing < aperture - .004


def test_twims_generator_rejects_known_unsafe_coarse_export(tmp_path):
    process = subprocess.run([sys.executable, str(ROOT / "tools/generate_twims_ring_array_example.py"),
                              "--output-dir", str(tmp_path / "out"), "--xy-nodes", "21"],
                             capture_output=True, text=True)
    assert process.returncode != 0
    assert "mask clearance" in process.stderr


def test_multi_event_runs_entire_ladder_without_accepting_missing_arrivals(tmp_path, monkeypatch):
    module = load("validation/scripts/physics/validate_multi_event_mode.py")
    monkeypatch.setattr(sys, "argv", ["multi"])
    args = module.parse_args()
    calls = []
    def run_case(*values, **kwargs):
        calls.append((values[2], kwargs["dt_override"]))
        return 0, .1, "fixture"
    monkeypatch.setattr(module, "run_case", run_case)
    case = SimpleNamespace(status="PASS", active_fraction=1., mean_vz_m_s=300.,
                           median_arrival_s=float("nan"), note="no arrivals")
    monkeypatch.setattr(module, "to_case_result", lambda *a: case)
    points, note = module.build_convergence_points(args, tmp_path / "input.json")
    assert len(calls) == len(set(calls)) == 10
    assert not points and "reference median arrival is not finite" in note
    assert module.evaluate_cases(args, case, case)[0] == "FAIL"
