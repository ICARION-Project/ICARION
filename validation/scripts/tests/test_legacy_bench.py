# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Synthetic negative controls; no physical campaign is executed."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest


def load_script(name):
    path = Path(__file__).resolve().parents[1] / "physics" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def mobility():
    return load_script("validate_gas_mixture_mobility")


@pytest.fixture
def complete_rows(mobility, tmp_path):
    rows = []
    for mixture in mobility.test_mixtures:
        path = tmp_path / (mixture["name"] + ".h5")
        with h5py.File(path, "w") as handle:
            handle["trajectory/time"] = [0., 1., 2.]
            handle["trajectory/positions"] = [[[0., 0., 0.]]] * 3
        expected = mobility.blancs_law(
            mobility.K0_He, mobility.K0_N2, mixture["He"], mixture["N2"],
            mobility.T_K, mobility.T_ref, mobility.P_Pa, mobility.P_ref,
        )
        velocity = expected * mobility.E_Vm
        rows.append(dict(mixture_name=mixture["name"], output_file=str(path),
                         status="COMPLETED_ANALYZED", K_expected=expected,
                         K_measured=velocity / mobility.E_Vm,
                         v_expected=velocity, v_measured=velocity,
                         error_pct=0., n_active=500))
    return rows


def test_five_case_success(mobility, complete_rows):
    result = mobility.evaluate_results(complete_rows)
    assert result["physical_status"] == "PHYSICAL_VALIDATION_PASS"
    assert result["passed_cases"] == result["expected_cases"] == 5


@pytest.mark.parametrize("mutation", [
    "partial", "empty", "simulation", "analysis", "missing", "nan", "inf",
    "duplicate", "additional", "reference", "zero_active",
])
def test_mixture_fail_closed(mobility, complete_rows, mutation):
    rows = complete_rows
    if mutation == "partial":
        rows = rows[:3]  # The historical surviving-subset gate accepted 3/3.
    elif mutation == "empty":
        rows = []
    elif mutation in ("simulation", "analysis"):
        rows[0]["status"] = mutation.upper() + "_FAILED"
    elif mutation == "missing":
        rows[0]["output_file"] += ".missing"
    elif mutation in ("nan", "inf"):
        rows[0]["K_measured"] = float(mutation)
    elif mutation == "duplicate":
        rows[-1] = rows[0].copy()
    elif mutation == "additional":
        rows.append(rows[0].copy())
    elif mutation == "reference":
        rows[0]["K_expected"] *= 2
    elif mutation == "zero_active":
        rows[0]["n_active"] = 0
    result = mobility.evaluate_results(rows)
    assert result["physical_status"] == "PHYSICAL_VALIDATION_FAIL"
    assert result["expected_cases"] == 5


@pytest.mark.parametrize("bad_value", [float("nan"), float("inf")])
def test_adaptive_sc_rejects_nonfinite_state(tmp_path, bad_value):
    module = load_script("validate_space_charge_adaptive_parity")
    path = tmp_path / "state.h5"
    with h5py.File(path, "w") as handle:
        handle["trajectory/positions"] = np.full((1, module.NUM_IONS, 3), bad_value)
        handle["trajectory/velocities"] = np.zeros((1, module.NUM_IONS, 3))
    with pytest.raises(ValueError, match="nonfinite"):
        module.load_state(path)


def test_historical_width_warns_without_changing_calculation(tmp_path):
    module = load_script("analyze_spacecharge")
    path = tmp_path / "cloud.h5"
    positions = np.array([[[0., 0., 0.], [2., 4., 6.]]])
    with h5py.File(path, "w") as handle:
        handle["trajectory/time"] = [0.]
        handle["trajectory/positions"] = positions
    with pytest.warns(RuntimeWarning, match="no survival/domain mask"):
        _, mean, std, radial = module.read_trajectory_stats(path)
    np.testing.assert_array_equal(mean, positions.mean(axis=1))
    np.testing.assert_array_equal(std, positions.std(axis=1))
    np.testing.assert_allclose(radial, np.sqrt(14.))


@pytest.mark.parametrize("index", range(5))
def test_mixture_config_schema_and_parameters(mobility, tmp_path, index):
    root = Path(__file__).resolve().parents[3]
    spec = importlib.util.spec_from_file_location("legacy_schema", root / "schema/validator.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    mixture = mobility.test_mixtures[index]
    path = tmp_path / "config.json"
    mobility.create_config(mixture["name"], mixture["He"], mixture["N2"], path)
    config = json.loads(path.read_text())
    valid, errors = module.IcarionConfigValidator(root / "schema").validate_config(config)
    assert valid, errors
    domain = config["domains"][0]
    assert domain["fields"]["DC"]["axial_V"] / domain["geometry"]["length_m"] == 1000.
    assert domain["env"]["pressure_Pa"] == 1000.
    assert domain["env"]["temperature_K"] == 300.
    assert {g["species"]: g["mole_fraction"] for g in domain["env"]["gas_mixture"]} == {
        species: mixture[key] for species, key in (("He", "He"), ("N2", "N2")) if mixture[key] > 0
    }
    assert config["simulation"]["dt_s"] == 1e-9
    assert config["simulation"]["total_time_s"] == 1e-4
    assert config["physics"]["collision_model"] == "HSS"


@pytest.mark.parametrize("runner, flag", [
    ("run_physics_suite.sh", "--icarion-bin"),
    ("run_instrument_suite.sh", "--binary"),
    ("performance/run_performance_suite.sh", "--icarion-bin"),
])
def test_runners_reject_missing_binary(tmp_path, runner, flag):
    scripts = Path(__file__).resolve().parents[1]
    result = subprocess.run(["bash", str(scripts / runner), flag, str(tmp_path / "absent")],
                            capture_output=True, text=True)
    assert result.returncode != 0


def test_ipm_preflight_requires_sibling_precompute(tmp_path):
    scripts = Path(__file__).resolve().parents[1]
    binary = tmp_path / "icarion_main"
    binary.symlink_to("/bin/true")
    result = subprocess.run([
        "bash", str(scripts / "run_physics_suite.sh"), "--icarion-bin", str(binary),
        "--dry-run", "ipm",
    ], capture_output=True, text=True)
    assert result.returncode != 0
    assert "precompute" in (result.stdout + result.stderr).lower()


@pytest.mark.parametrize("name", ["gas_flow_transport", "combined_drift"])
def test_import_and_log_lifetime(tmp_path, monkeypatch, name):
    run_dir = tmp_path / "fresh"
    monkeypatch.setenv("ICARION_VALIDATION_RUN_DIR", str(run_dir))
    module = load_script("validate_" + name)
    assert not run_dir.exists()
    assert module.log_handle is None
    monkeypatch.setattr(module, "ICARION_BIN", Path("/bin/true"))
    handles = []

    def fail():
        handles.append(module.log_handle)
        module.log("retained diagnostic")
        raise RuntimeError("synthetic failure")

    monkeypatch.setattr(module, "run_validation", fail)
    with pytest.raises(RuntimeError, match="synthetic failure"):
        module.main()
    assert handles[0].closed
    assert module.log_handle is None
    before = module.LOG_FILE.read_bytes()
    assert b"retained diagnostic" in before and b"EXECUTION_FAIL" in before
    load_script("validate_" + name)
    assert module.LOG_FILE.read_bytes() == before
    with pytest.raises(FileExistsError):
        module.main()
    assert module.LOG_FILE.read_bytes() == before


@pytest.mark.parametrize("name", ["gas_flow_transport", "combined_drift"])
def test_fresh_run_log_closed_normally(tmp_path, monkeypatch, name):
    monkeypatch.setenv("ICARION_VALIDATION_RUN_DIR", str(tmp_path / "run"))
    module = load_script("validate_" + name)
    monkeypatch.setattr(module, "ICARION_BIN", Path("/bin/true"))
    handles = []

    def success():
        handles.append(module.log_handle)
        module.log("success")
        return 0

    monkeypatch.setattr(module, "run_validation", success)
    assert module.main() == 0
    assert handles[0].closed
    assert module.LOG_FILE.read_text() == "success\n"


@pytest.mark.parametrize("failure", [None, "missing", "simulation", "analysis", "nonfinite"])
def test_reaction_workflow_analysis(tmp_path, monkeypatch, failure):
    import argparse

    module = load_script("validate_reaction_kinetics")
    source = tmp_path / "input.json"
    source.write_text(json.dumps({"physics": {"collision_model": "None"},
                                 "domains": [{"domain_index": 0}],
                                 "output": {"trajectory_file": "test.h5"}}))
    scenario = module.Scenario("equilibrium", "fixture", [module.ScenarioRun("fixture", source)])
    monkeypatch.setattr(module, "SCENARIOS", {"equilibrium": scenario})
    monkeypatch.setattr(module, "scenario_notes", lambda scenario: [])
    root = tmp_path / "run"
    monkeypatch.setattr(module, "parse_args", lambda: argparse.Namespace(
        icarion_bin=Path("/bin/true"), output_root=root, log_dir=None,
        scenarios=[], dry_run=False))
    called = []

    def simulate(config_path, binary, dry_run, logf):
        called.append("simulation")
        assert binary == Path("/bin/true")
        config = json.loads(config_path.read_text())
        assert config["physics"]["collision_model"] == "NoCollisions"
        if failure not in ("missing", "simulation"):
            with h5py.File(Path(config["output"]["folder"]) / "test.h5", "w") as handle:
                handle["trajectory/time"] = [0., float("nan") if failure == "nonfinite" else 1.]
                handle["trajectory/species_ids"] = np.array([["H3O+"], ["PentanalH+"]], dtype="S")
        return failure != "simulation"

    def analyze(output):
        from analyze_reactions import ScenarioReport

        assert called == ["simulation"]
        called.append("analysis")
        assert output == root
        if failure == "analysis":
            raise ValueError("synthetic analyzer failure")
        return ScenarioReport("fixture", ["finite diagnostic"], [])

    monkeypatch.setattr(module, "run_simulation", simulate)
    monkeypatch.setitem(module.ANALYZERS, "equilibrium", analyze)
    assert module.main() == (0 if failure is None else 1)
    report = json.loads((root / "execution_summary.json").read_text())
    assert report["physical_status"] == "PHYSICAL_VALIDATION_NOT_ESTABLISHED"
    assert report["expected"] == 1
    assert report["analyzed"] == (1 if failure is None else 0)
    assert ("analysis" in called) == (failure in (None, "analysis"))


def test_inventory_static_classification():
    root = Path(__file__).resolve().parents[3]
    spec = importlib.util.spec_from_file_location("inventory_b1", root / "validation/audits/v1.2/inventory_b1.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.classify(Path("validation/configs/instruments/quadrupole_old_partial/a.json"))[0] == "C"
    assert module.classify(Path("validation/configs/instruments/quadrupole/a.json"))[0] == "A"
    assert module.classify(Path("validation/configs/physics/transport/a.json"))[0] == "D"


def test_missing_required_configuration(tmp_path):
    script = Path(__file__).resolve().parents[1] / "check_required_configs.py"
    spec = importlib.util.spec_from_file_location("required_configs", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    directory = tmp_path / "validation/configs/instruments/ims"
    directory.mkdir(parents=True)
    present, missing = directory / "present.json", directory / "missing.json"
    present.write_text("{}")
    inventory = tmp_path / "inventory.csv"
    inventory.write_text("path,classification\nvalidation/configs/instruments/ims/present.json,A\n"
                         "validation/configs/instruments/ims/missing.json,A\n")
    assert module.missing_configs(directory, root=tmp_path, inventory=inventory) == [missing]
    missing.write_text("{}")
    assert module.missing_configs(directory, root=tmp_path, inventory=inventory) == []


@pytest.mark.parametrize("name", ["validate_tims_elution", "validate_ou_comparison"])
def test_additional_imports_create_no_output(tmp_path, monkeypatch, name):
    root = tmp_path / "never-created"
    monkeypatch.setenv("ICARION_VALIDATION_RUN_DIR", str(root))
    load_script(name)
    assert not root.exists()


def test_ou_equivalent_zero_field_config():
    module = load_script("validate_ou_comparison")
    root = Path(__file__).resolve().parents[3]
    spec = importlib.util.spec_from_file_location("schema_ou", root / "schema/validator.py")
    validator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(validator)
    for model in module.MODELS:
        config = module._build_config(model, "test.h5")
        valid, errors = validator.IcarionConfigValidator(root / "schema").validate_config(config)
        if model["collision_model"] == "Friction":
            assert valid, errors
        else:
            # The mandatory HSD comparison remains in the runner and fails;
            # schema support must not pretend its OU rate law is established.
            assert not valid
            assert errors
        domain = config["domains"][0]
        assert domain["environment"]["gas_species"] == "He"
        assert domain["fields"] == {}
        assert domain["geometry"] == {"origin_m": [0., 0., -5.], "radius_m": 10, "length_m": 10}


def test_all_thermalization_generated_schemas_and_workload(tmp_path):
    root = Path(__file__).resolve().parents[3]
    script = root / "validation/scripts/thermalization/generate_thermalization_configs.py"
    spec = importlib.util.spec_from_file_location("thermal_generator", script)
    generator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(generator)
    spec = importlib.util.spec_from_file_location("thermal_schema", root / "schema/validator.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    validator = module.IcarionConfigValidator(root / "schema")
    output = tmp_path / "configs"
    generator.main(["--output-dir", str(output)])
    configs = sorted(output.glob("*.json"))
    assert len(configs) == 90
    for path in configs:
        config = json.loads(path.read_text())
        valid, errors = validator.validate_config(config)
        assert valid, errors
        domain = config["domains"][0]
        assert domain["environment"]["gas_species"] == "He"
        assert domain["fields"] == {}
        assert config["simulation"]["integrator"] == "RK4"
        assert config["simulation"]["total_time_s"] > config["simulation"]["dt_s"] > 0
        assert config["physics"]["enable_space_charge"] is False


def test_reaction_migration_preserves_physical_payload(tmp_path):
    module = load_script("validate_reaction_kinetics")
    count = 0
    for scenario in module.SCENARIOS.values():
        for run in scenario.runs:
            original = json.loads(run.config_path.read_text())
            snapshot = tmp_path / run.config_path.name
            module.prepare_config_for_run(run.config_path, tmp_path / "output", snapshot)
            migrated = json.loads(snapshot.read_text())
            original.pop("output")
            migrated.pop("output")
            for key in ("species_database", "reaction_database"):
                if key in original:
                    original[key] = str((run.config_path.parent / original[key]).resolve())
            if original["physics"]["collision_model"] == "None":
                original["physics"]["collision_model"] = "NoCollisions"
            for index, domain in enumerate(original["domains"]):
                assert domain.pop("domain_index", index) == index
            assert migrated == original
            count += 1
    assert count == 8


@pytest.mark.parametrize("name", ["validate_gas_flow_transport", "validate_combined_drift"])
def test_transport_corrupt_output_retains_complete_summary(tmp_path, monkeypatch, name):
    module = load_script(name)
    monkeypatch.setattr(module, "RESULTS_DIR", tmp_path)
    corrupt = tmp_path / "corrupt.h5"
    corrupt.write_text("not HDF5")
    monkeypatch.setattr(module, "run_simulation", lambda *args: corrupt)

    def plot_failure(results):
        raise RuntimeError("synthetic plot failure")

    monkeypatch.setattr(module, "plot_results", plot_failure)
    assert module.run_validation() == 1
    report = json.loads((tmp_path / "summary.json").read_text())
    assert report["expected"] == report["attempted"] == report["executed"] > 0
    assert report["valid_output"] == report["analyzed"] == report["physically_validated"] == 0
    assert report["failed"] == report["expected"]


def test_standalone_reaction_analyzer_preserves_existing_output(tmp_path, monkeypatch):
    module = load_script("analyze_reactions")
    output = tmp_path / "old-figures"
    output.mkdir()
    original = output / "first_order_decay_plot.png"
    original.write_bytes(b"historical-figure")
    monkeypatch.setattr(sys, "argv", ["analyze_reactions", str(tmp_path), "--output-dir", str(output)])
    with pytest.raises(FileExistsError):
        module.main()
    assert original.read_bytes() == b"historical-figure"


@pytest.mark.parametrize("bad", [False, True])
def test_thermalization_diagnostic(tmp_path, bad):
    scripts = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location("thermal_analysis", scripts / "thermalization/analyze_thermalization_complete.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    path = tmp_path / "thermal.h5"
    rng = np.random.default_rng(42)
    with h5py.File(path, "w") as handle:
        velocities = rng.normal(size=(3, 200, 3)) * 300
        if bad:
            velocities[0, 0, 0] = float("nan")
        handle["trajectory/velocities"] = velocities
        handle["trajectory/time"] = [0., 1., 2.]
        handle["domains/domain_0/environment/temperature_K"] = 300.
        handle["domains/domain_0/environment/pressure_Pa"] = 20.
        handle["ions/initial_species_id"] = np.array(["H3O+"] * 200, dtype="S")
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"output": {"folder": str(tmp_path), "trajectory_file": path.name}}))
    report_path = tmp_path / "analysis.json"
    assert module.case_report(config, report_path) == int(bad)
    report = json.loads(report_path.read_text())
    assert report["physical_status"] == "PHYSICAL_VALIDATION_NOT_ESTABLISHED"
    assert report["analysis_status"] == ("ANALYSIS_FAIL" if bad else "ANALYSIS_PASS")


@pytest.fixture
def fake_simulator(tmp_path):
    script = tmp_path / "selected_icarion"
    script.write_text('''#!/usr/bin/env python3
import json,sys
from pathlib import Path
import h5py
import numpy as np
c=json.loads(Path(sys.argv[1]).read_text())
print("selected executable", flush=True)
out=Path(c["output"]["folder"])
out.mkdir(parents=True, exist_ok=True)
with h5py.File(out/c["output"]["trajectory_file"], "w") as f:
    f["trajectory/time"]=[0.,0.0001,0.0002]
    p=np.zeros((3,200,3));p[:,:,2]=np.array([0.,.01,.02])[:,None]
    f["trajectory/positions"]=p
    f["trajectory/velocities"]=np.random.default_rng(42).normal(size=(3,200,3))*300
    f["ions/initial_species_id"]=np.array(["H3O+"]*200,dtype="S")
    f["domains/domain_0/fields/dc/axial_V"]=200.
    f["domains/domain_0/geometry/length_m"]=.2
    f["domains/domain_0/environment/pressure_Pa"]=1000.
    f["domains/domain_0/environment/temperature_K"]=300.
    f["domains/domain_0/environment/particle_density_m3"]=2.4e23
''')
    script.chmod(0o755)
    return script


@pytest.mark.parametrize("binary_mode", ["success", "missing_output", "failure"])
def test_instrument_end_to_end_reporting(tmp_path, mobility, fake_simulator, binary_mode):
    scripts = Path(__file__).resolve().parents[1]
    configs = tmp_path / "configs"
    configs.mkdir()
    mobility.create_config("test", 1., 0., configs / "ims_test.json")
    binary = fake_simulator if binary_mode == "success" else Path("/bin/true" if binary_mode == "missing_output" else "/bin/false")
    output = tmp_path / "output"
    result = subprocess.run(["bash", str(scripts / "run_instrument_tests.sh"),
                             "-b", str(binary), "-c", str(configs), "-o", str(output), "ims"],
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == (0 if binary_mode == "success" else 1), result.stdout + result.stderr
    report = json.loads((output / "summary.json").read_text())
    assert report["expected"] == report["attempted"] == 1
    assert report["physically_validated"] == 0
    assert report["analyzed"] == (1 if binary_mode == "success" else 0)
    assert report["binary"] == str(binary.resolve())
    assert list(output.rglob("*.exitcode"))
    # The prior output cannot be overwritten even by the successful executable.
    rerun = subprocess.run(["bash", str(scripts / "run_instrument_tests.sh"),
                            "-b", str(binary), "-c", str(configs), "-o", str(output), "ims"],
                           capture_output=True, text=True)
    assert rerun.returncode != 0


def test_thermal_runner_invokes_analyzer(tmp_path, mobility, fake_simulator, monkeypatch):
    scripts = Path(__file__).resolve().parents[1]
    config = tmp_path / "thermal.json"
    mobility.create_config("test", 1., 0., config)
    output = tmp_path / "thermal-output"
    monkeypatch.setenv("ICARION_BIN", str(fake_simulator))
    monkeypatch.setenv("THERM_CASE_OUTPUT_DIR", str(output))
    result = subprocess.run(["bash", str(scripts / "thermalization/test_single_config.sh"), str(config)],
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stdout + result.stderr
    report = json.loads((output / "analysis.json").read_text())
    assert report["analysis_status"] == "ANALYSIS_PASS"
    assert report["physical_status"] == "PHYSICAL_VALIDATION_NOT_ESTABLISHED"


@pytest.mark.parametrize("selection", ["positive", "empty", "failure"])
def test_performance_completion(tmp_path, mobility, fake_simulator, selection):
    scripts = Path(__file__).resolve().parents[1]
    configs = tmp_path / "configs"
    configs.mkdir()
    if selection != "empty":
        mobility.create_config("test", 1., 0., configs / "scaling_baseline_fixture.json")
    binary = Path("/bin/false") if selection == "failure" else fake_simulator
    output = tmp_path / "run"
    result = subprocess.run(["bash", str(scripts / "performance/run_performance_suite.sh"),
                             "--icarion-bin", str(binary), "--config-dir", str(configs),
                             "--threads", "2", "--run-dir", str(output), "baseline"],
                            capture_output=True, text=True, timeout=30)
    assert (result.returncode == 0) == (selection == "positive"), result.stdout + result.stderr
    if selection != "empty":
        report = json.loads((output / "performance_summary.json").read_text())
        assert report["expected"] == 1
        assert report["analyzed"] == (1 if selection == "positive" else 0)
