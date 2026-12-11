# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Known species/frequency and termination/proxy contracts for validation helpers."""

import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[3]


def load_helper(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def helpers():
    return (
        load_helper("orbitrap_plural", "validation/scripts/instrumentation/orbitrap/analyze_orbitrap_frequencies.py"),
        load_helper("orbitrap_singular", "validation/scripts/instrumentation/orbitrap/analyze_orbitrap_frequency.py"),
        load_helper("tims", "validation/scripts/physics/validate_tims_elution.py"),
    )


def frequency_fixture(path, numeric):
    """Two exact FFT-bin sinusoids with unequal masses and reordered metadata."""
    count, dt = 4096, 1e-7
    time = np.arange(count) * dt
    expected = {"Light+": 64 / (count * dt), "Heavy+": 32 / (count * dt)}
    positions = np.zeros((count, 3, 3))
    for i, species in enumerate(("Heavy+", "Light+", "Light+")):
        positions[:, i, 2] = 0.002 + (i + 1) * 1e-4 * np.sin(
            2 * np.pi * expected[species] * time + 0.3
        )
    with h5py.File(path, "w") as f:
        f["trajectory/time"] = time
        f["trajectory/positions"] = positions
        strings = h5py.string_dtype("utf-8")
        if numeric:
            f["trajectory/species_id_indices"] = np.tile([0, 1, 1], (count, 1)).astype(np.uint32)
            f["trajectory/species_pool"] = np.asarray(["Heavy+", "Light+"], dtype=strings)
        else:
            f["trajectory/species_ids"] = np.tile(
                np.asarray(["Heavy+", "Light+", "Light+"], dtype=strings), (count, 1)
            )
        f["metadata/species/names"] = np.asarray(["Unused+", "Light+", "Heavy+"], dtype=strings)
        f["metadata/species/mass_kg"] = np.asarray([100., 20., 80.]) * 1.66054e-27
    return expected, time, positions


@pytest.mark.parametrize("numeric", [False, True])
def test_orbitrap_known_frequency_and_species_selection(tmp_path, helpers, numeric):
    plural = helpers[0]
    path = tmp_path / "orbitrap_known.h5"
    expected, time, positions = frequency_fixture(path, numeric)
    result = plural.measure_axial_frequency(path)
    assert set(result) == set(expected)
    for name, frequency in expected.items():
        row = result[name]
        assert row["f_z_fft_Hz"] == pytest.approx(frequency, rel=1e-12)
        # Crossings are sampled; allow one time-bin error over the observed span.
        assert row["f_z_crossing_Hz"] == pytest.approx(frequency, rel=2 / len(time))
        assert row["mass_amu"] == pytest.approx(20 if name == "Light+" else 80)
        indices = [1, 2] if name == "Light+" else [0]
        assert row["n_ions"] == len(indices)
        np.testing.assert_array_equal(row["z_trajectory"], positions[:, indices, 2].mean(axis=1))
    selected = plural.measure_axial_frequency(path, species_filter="Light+")
    assert set(selected) == {"Light+"}
    np.testing.assert_array_equal(selected["Light+"]["power"], result["Light+"]["power"])


def test_orbitrap_equivalent_representations(tmp_path, helpers):
    paths = [tmp_path / "strings.h5", tmp_path / "numeric.h5"]
    for path, numeric in zip(paths, [False, True]):
        frequency_fixture(path, numeric)
    a, b = [helpers[0].measure_axial_frequency(p) for p in paths]
    assert a.keys() == b.keys()
    for name in a:
        assert a[name].keys() == b[name].keys()
        for key in a[name]:
            np.testing.assert_array_equal(a[name][key], b[name][key])


@pytest.mark.parametrize("numeric", [False, True])
def test_singular_orbitrap_analytical_fixture(tmp_path, helpers, numeric):
    path = tmp_path / "known.h5"
    expected, _, _ = frequency_fixture(path, numeric)
    # Match the existing analytical curvature relation, with q=+e and mass20u.
    geometry = {"radius_char_m": .015, "radius_in_m": .005, "radius_out_m": .02}
    denominator = .015**2 * np.log(.02 / .005) - .5 * (.02**2 - .005**2)
    curvature = (2 * np.pi * expected["Light+"])**2 * (20 * 1.66053906660e-27) / 1.602176634e-19
    config = {"domains": [{"fields": {"DC": {"radial_V": curvature * denominator / 2}},
                            "geometry": geometry}],
              "ions": {"species": [{"id": "Light+", "mass_amu": 20},
                                     {"id": "Heavy+", "mass_amu": 80}]}}
    config_path = tmp_path / "known.json"
    config_path.write_text(json.dumps(config))
    result = helpers[1].analyze_trajectory(path, config_path=config_path)
    assert {r["species"] for r in result} == set(expected)
    for row in result:
        assert row["f_measured_Hz"] == pytest.approx(expected[row["species"]], rel=1e-12)
        assert row["f_theory_Hz"] == pytest.approx(expected[row["species"]], rel=1e-12)
        assert row["ions_used"] == (2 if row["species"] == "Light+" else 1)


@pytest.mark.parametrize("numeric", [False, True])
def test_orbitrap_standalone_entry(tmp_path, helpers, numeric):
    working = tmp_path / "working"
    working.mkdir()
    data = tmp_path / "results/v1.0.0_test/instruments/orbitrap"
    data.mkdir(parents=True)
    expected, _, _ = frequency_fixture(data / "orbitrap_known.h5", numeric)
    script = ROOT / "validation/scripts/instrumentation/orbitrap/analyze_orbitrap_frequencies.py"
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1")
    run = subprocess.run([sys.executable, str(script)], cwd=working, env=env,
                         capture_output=True, text=True, timeout=30)
    assert run.returncode == 0, run.stdout + run.stderr
    for frequency in expected.values():
        assert f"{frequency/1000:.2f} kHz (FFT)" in run.stdout
    for name in ["orbitrap_frequency_scaling.png", "orbitrap_trajectories.png"]:
        assert (data.parent / name).stat().st_size > 100


def test_orbitrap_import_does_not_run_driver(tmp_path):
    script = ROOT / "validation/scripts/instrumentation/orbitrap/analyze_orbitrap_frequencies.py"
    code = ("import importlib.util; "
            f"s=importlib.util.spec_from_file_location('checked', {str(script)!r}); "
            "m=importlib.util.module_from_spec(s); s.loader.exec_module(m); print('IMPORTED')")
    run = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, capture_output=True,
                         text=True, timeout=30)
    assert run.returncode == 0 and run.stdout.strip() == "IMPORTED", run.stdout + run.stderr
    assert not list(tmp_path.iterdir())


def tims_fixture(path, deaths, names=None):
    with h5py.File(path, "w") as f:
        f["ions/initial_species_id"] = np.asarray(
            names or ["ReserpineH+"] * len(deaths), dtype=h5py.string_dtype("utf-8")
        )
        f["ions/death_time_s"] = deaths


@pytest.mark.parametrize("deaths,counts,mean,std", [
    ([-1.], (0, 1, 0, 0), None, None),
    ([0.], (1, 0, 1, 0), None, None),
    ([.002], (1, 0, 0, 1), .002, 0.),
    ([-1., 0., .001, .003], (3, 1, 1, 2), .002, .001),
])
def test_tims_recorded_population_and_unchanged_timing_proxy(tmp_path, helpers, deaths, counts, mean, std):
    path = tmp_path / "populations.h5"
    tims_fixture(path, deaths)
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        row = helpers[2].analyze_elution(path)["ReserpineH+"]
    assert tuple(row[k] for k in ["n_terminated", "n_no_recorded_death",
                                  "n_zero_time_terminated", "n_eluted"]) == counts
    assert row["n_not_eluted"] == len(deaths) - counts[-1]  # legacy proxy complement
    if mean is None:
        assert row["mean_s"] is None and row["std_s"] is None
    else:
        assert row["mean_s"] == pytest.approx(mean)
        assert row["std_s"] == pytest.approx(std)
    assert "all remain trapped" not in output.getvalue()
    assert "n_detector_crossings" not in row  # no detector method introduced


@pytest.mark.parametrize("invalid", [float("nan"), float("inf"), -float("inf")])
def test_tims_invalid_death_is_not_survival(tmp_path, helpers, invalid):
    path = tmp_path / "invalid.h5"
    tims_fixture(path, [invalid])
    with pytest.raises(ValueError, match="finite"):
        helpers[2].analyze_elution(path)


def test_tims_existing_gate_accepts_order_and_rejects_reversal_and_zero_only(tmp_path, helpers):
    tims = helpers[2]
    names, deaths = [], []
    for species in tims.SPECIES:
        time = tims.compute_theoretical_elution(species["K0_cm2Vs"])
        names += [species["id"]] * 4
        deaths += [-1., 0., time - 2e-6, time + 2e-6]
    path = tmp_path / "ordered.h5"
    tims_fixture(path, deaths, names)
    result = tims.analyze_elution(path)
    assert tims.validate(result)
    for row in result.values():
        assert row["n_eluted"] == 2 and row["n_terminated"] == 3
        assert row["std_s"] == pytest.approx(2e-6)
        assert row["theory_err_pct"] == pytest.approx(0., abs=1e-12)
    reversed_result = {name: dict(row) for name, row in result.items()}
    a, b = tims.EXPECTED_ORDER[0], tims.EXPECTED_ORDER[-1]
    reversed_result[a]["mean_s"], reversed_result[b]["mean_s"] = (
        reversed_result[b]["mean_s"], reversed_result[a]["mean_s"])
    assert not tims.validate(reversed_result)
    path = tmp_path / "zeros.h5"
    tims_fixture(path, [0.] * 3, tims.EXPECTED_ORDER)
    zero = tims.analyze_elution(path)
    assert all(r["n_terminated"] == 1 and r["n_eluted"] == 0 for r in zero.values())
    assert not tims.validate(zero)


@pytest.mark.parametrize("mutation", ["native_default", "legacy_matches_native_rule"])
def test_corrected_schema_regression_rejects_native_through_legacy(tmp_path, monkeypatch, mutation):
    framework = load_helper("framework_negative", "validation/scripts/tests/test_framework_contracts.py")
    schema = json.loads((ROOT / "schema/fields.schema.json").read_text())
    term = schema["properties"]["field_array_terms"]["items"]
    if mutation == "native_default":
        term["properties"]["field_evaluation_method"]["default"] = "native_fem"
    else:
        term["allOf"][0]["if"]["properties"]["field_evaluation_method"] = {
            "enum": ["native_fem", "stored_field"]}
    root = tmp_path / "fixture"
    (root / "schema").mkdir(parents=True)
    (root / "schema/fields.schema.json").write_text(json.dumps(schema))
    monkeypatch.setattr(framework, "ROOT", root)
    with pytest.raises(AssertionError):
        framework.test_legacy_field_methods_do_not_silently_select_native_fem()
