# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Final B1 contract controls; no expensive simulation campaigns."""

import copy
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[3]


def load(relative):
    path = ROOT / relative
    name = "b1_final_" + path.stem
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_all_instrument_migrations_preserve_physical_input():
    module = load("validation/scripts/instrumentation/prepare_config.py")
    validator = load("schema/validator.py").IcarionConfigValidator(ROOT / "schema")
    count = 0
    for family in ("ims", "tof", "lqit", "quadrupole", "orbitrap", "fticr"):
        for path in sorted((ROOT / "validation/configs/instruments" / family).glob("*.json")):
            original = json.loads(path.read_text())
            snapshot = copy.deepcopy(original)
            migrated = module.migrate(original, path, 4)
            valid, errors = validator.validate_config(migrated)
            assert valid, (path, errors)
            assert original == snapshot
            expected = copy.deepcopy(original)
            expected["simulation"].pop("num_threads", None)
            expected.pop("species_database_path", None)
            expected["species_database"] = str(ROOT / "data/species_database_v1.json")
            if expected["physics"]["collision_model"] == "None":
                expected["physics"]["collision_model"] = "NoCollisions"
            for i, domain in enumerate(expected["domains"]):
                assert domain.pop("domain_index", i) == i
            assert migrated == expected
            count += 1
    assert count == 153


@pytest.mark.parametrize("model", ["HSS", "EHSS"])
def test_database_dependencies_and_unused_samples(tmp_path, model):
    module = load("validation/scripts/thermalization/database_identity.py")
    geometry = tmp_path / "geometry.json"
    geometry.write_text('{"physical": "fixture"}')
    db = tmp_path / "database.json"
    props = {"mass_amu": 19.02, "charge": 1, "geometry_file": geometry.name,
             "EHSS_samples_file": "missing-legacy.json", "ipm_samples_file": "missing-ipm.h5"}
    db.write_text(json.dumps({"species": {"H3O+": props}}))
    config = {"physics": {"collision_model": model}, "ions": {"species": [{"species_id": "H3O+"}]}}
    before = module.database_provenance(config, db)
    assert all(not x["required_by_selected_model"] for x in before["unused_legacy_references"])
    props["EHSS_samples_file"] = "different-legacy.json"
    db.write_text(json.dumps({"species": {"H3O+": props}}))
    after = module.database_provenance(config, db)
    assert before["database"]["sha256"] != after["database"]["sha256"]
    assert before["required"] == after["required"]
    if model == "EHSS":
        props["gr_hss_precompute_file"] = "missing-required.h5"
        db.write_text(json.dumps({"species": {"H3O+": props}}))
        with pytest.raises(ValueError, match="Missing required collision input"):
            module.database_provenance(config, db)


def test_thermal_generator_uses_local_database():
    module = load("validation/scripts/thermalization/generate_thermalization_configs.py")
    config = module.generate_config("26DTBPH+", "EHSS", 300, 20.)
    assert config["species_database"] == str(ROOT / "data/species_database_v1.json")


@pytest.mark.parametrize("mutation", ["valid", "escaped", "missing", "duplicate", "nested"])
def test_twims_explicit_configuration_scope(tmp_path, mutation):
    module = load("validation/scripts/physics/validate_twims_fieldsolver_example.py")
    output = tmp_path / "fresh-output"
    phase = tmp_path / "phase.json"
    phase.write_text(json.dumps({"fieldsolver": {"outputs": [{"path": str(output / "map.h5")} ]}}))
    config = {"output": {"folder": str(output), "trajectory_file": "trajectory.h5"},
              "fieldsolver_preprocessing": {"solves": [{"config": phase.name}]}}
    expected = 1
    if mutation == "escaped":
        config["output"]["trajectory_file"] = "../historical.h5"
    elif mutation == "missing":
        config["fieldsolver_preprocessing"]["solves"] = []
    elif mutation == "duplicate":
        config["fieldsolver_preprocessing"]["solves"] *= 2
        expected = 2
    elif mutation == "nested":
        config["fieldsolver_preprocessing"]["geometry_builds"] = [{}]
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    if mutation == "valid":
        parsed, phases = module.validate_output_scope(path, output, expected)
        assert parsed == config and phases == [phase]
    else:
        with pytest.raises(ValueError):
            module.validate_output_scope(path, output, expected)
    assert not output.exists()


@pytest.mark.parametrize("suite", ["physics", "instrument"])
def test_mandatory_manifest_failure_stops_suite(tmp_path, suite):
    shim = tmp_path / "python3"
    real = sys.executable
    shim.write_text('#!/bin/bash\ncase "${2:-}" in */manifest.*.json) exit 17;; esac\nexec '
                    + repr(real) + ' "$@"\n')
    shim.chmod(0o755)
    binary = tmp_path / "icarion"
    marker = tmp_path / "launched"
    binary.write_text(f"#!/bin/bash\ntouch '{marker}'\nexit 0\n")
    binary.chmod(0o755)
    env = dict(os.environ, PATH=str(tmp_path) + os.pathsep + os.environ["PATH"], PYTHON_BIN=str(shim))
    runner = ROOT / "validation/scripts" / f"run_{suite}_suite.sh"
    command = ["bash", str(runner), "--run-dir", str(tmp_path / "run")]
    command += ["--icarion-bin", str(binary), "gas_flow"] if suite == "physics" else ["--binary", str(binary), "ims"]
    result = subprocess.run(command, env=env, capture_output=True, text=True, timeout=20)
    assert result.returncode == 17, result.stdout + result.stderr
    assert not marker.exists()


@pytest.mark.parametrize("name", ["validate_ipm", "validate_twims_fieldsolver_example", "validate_multi_event_mode", "validate_output_diagnostics_e2e"])
def test_dynamic_runner_import_is_read_only(tmp_path, monkeypatch, name):
    output = tmp_path / "not-created"
    monkeypatch.setenv("ICARION_VALIDATION_RUN_DIR", str(output))
    load("validation/scripts/physics/" + name + ".py")
    assert not output.exists()


def test_empty_output_diagnostics_is_not_pass():
    module = load("validation/scripts/physics/validate_output_diagnostics_e2e.py")
    assert module.summarize_status([]) == "FAIL"


def test_output_diagnostics_analyzer_failures_are_retained():
    module = load('validation/scripts/physics/validate_output_diagnostics_e2e.py')
    assert module.summarize_status(module.checked_analysis('empty', lambda: [])) == 'FAIL'

    def broken():
        raise ValueError('corrupt output')

    assert module.summarize_status(module.checked_analysis('broken', broken)) == 'FAIL'


def test_missing_dynamic_inventory_is_rejected(tmp_path):
    module = load('validation/audits/v1.2/inventory_b1.py')
    with pytest.raises(ValueError, match='Missing/duplicate'):
        module.write_scope([], tmp_path)


@pytest.mark.parametrize('binary,code', [('/bin/true', 0), ('/bin/false', 1)])
def test_process_receipts_preserve_exit_and_identity(tmp_path, binary, code):
    module = load('validation/scripts/physics/execution_evidence.py')
    config = tmp_path / 'config.json'
    config.write_text('{}')
    log = tmp_path / 'process.log'
    result, _, _ = module.run_recorded([binary, str(config)], cwd=tmp_path, log_path=log, timeout=2)
    receipt = json.loads(log.with_suffix('.log.process.json').read_text())
    assert result == receipt['returncode'] == code
    assert receipt['config_sha256'][str(config)] == module.sha256(config)
    assert receipt['executable_sha256'] == module.sha256(binary)
    assert log.is_file()


def test_process_manifest_failure_prevents_execution(tmp_path, monkeypatch):
    module = load('validation/scripts/physics/execution_evidence.py')
    log = tmp_path / 'process.log'
    log.with_suffix('.log.process.json').mkdir()
    monkeypatch.setattr(module.subprocess, 'run', lambda *a, **k: pytest.fail('Process must not run'))
    with pytest.raises(FileExistsError):
        module.run_recorded(['/bin/true'], cwd=tmp_path, log_path=log, timeout=2)
    with pytest.raises(FileNotFoundError):
        module.run_recorded([str(tmp_path / 'unavailable')], cwd=tmp_path, log_path=tmp_path / 'other.log', timeout=2)


def test_missing_dynamic_case_and_zero_case_rejected():
    module = load('validation/scripts/physics/execution_evidence.py')
    rows = [dict(id='present', attempted=True, executed=True, valid_output=True, analyzed=True),
            dict(id='missing', attempted=False, executed=False, valid_output=False, analyzed=False)]
    result = module.case_counts(rows)
    assert result['expected'] == 2 and result['missing'] == result['failed'] == 1
    with pytest.raises(ValueError):
        module.case_counts([])
    with pytest.raises(ValueError):
        module.case_counts([rows[0], rows[0]])


def test_incomplete_multi_event_convergence_rejects_success(tmp_path, monkeypatch):
    module = load('validation/scripts/physics/validate_multi_event_mode.py')
    monkeypatch.setattr(sys, 'argv', ['multi', '--icarion-bin', '/bin/true'])
    monkeypatch.setattr(module, 'OUT_DIR', tmp_path / 'output')
    monkeypatch.setattr(module, 'LOG_DIR', tmp_path / 'logs')
    monkeypatch.setattr(module, 'run_case', lambda *a, **k: (0, 0., ''))
    monkeypatch.setattr(module, 'to_case_result', lambda name, *a: SimpleNamespace(
        name=name, status='PASS', active_fraction=1., mean_vz_m_s=1., collision_substeps=2, note='fixture'))
    monkeypatch.setattr(module, 'evaluate_cases', lambda *a: ('PASS', 'fixture'))
    point = SimpleNamespace(mode='single', dt_s=1e-9, median_arrival_s=1., rel_err_vs_ref=0.,
                            active_fraction=1., active_delta_vs_ref=0.)
    monkeypatch.setattr(module, 'build_convergence_points', lambda *a: ([point], 'later case failed'))
    assert module.main() == 1
    report = json.loads((module.OUT_DIR / 'multi_event_gate_summary.json').read_text())
    assert report['status'] == report['convergence_gate']['status'] == 'FAIL'
    assert report['completion']['expected'] == 12
