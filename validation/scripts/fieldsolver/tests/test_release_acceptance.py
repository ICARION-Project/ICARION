# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Synthetic adversarial acceptance tests: never run a physical campaign."""
from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

import h5py
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import release_acceptance as gate  # noqa: E402
import test_suite_evidence as suites  # noqa: E402


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")


def junit(path, names=("one",), *, failure=False, skipped=False):
    body = "".join(f'<testcase name="{name}">{"<failure/>" if failure and i == 0 else ""}'
                   f'{"<skipped/>" if skipped and i == 0 else ""}</testcase>'
                   for i, name in enumerate(names))
    path.write_text(f'<testsuite tests="{len(names)}" failures="{int(failure)}" '
                    f'skipped="{int(skipped)}">{body}</testsuite>', encoding="utf-8")


@pytest.mark.parametrize("damage", ["failed", "missing", "malformed", "empty", "exit", "skip",
                                     "count", "mandatory", "duplicate", "notrun"])
def test_junit_rejects_invalid_evidence(tmp_path, damage):
    path = tmp_path / "junit.xml"
    junit(path, tuple(f"test{i}" for i in range(252)), failure=damage == "failed",
          skipped=damage == "skip")
    if damage == "missing":
        path.unlink()
    elif damage == "malformed":
        path.write_text("1 failed, 251 passed in 34.03s")
    elif damage == "empty":
        junit(path, ())
    elif damage == "count":
        path.write_text('<testsuite tests="100"><testcase name="one"/></testsuite>')
    elif damage == "duplicate":
        junit(path, ("one", "one"))
    elif damage == "notrun":
        path.write_text('<testsuite tests="1"><testcase name="one" status="notrun"/></testsuite>')
    with pytest.raises(ValueError):
        suites.inspect_junit(path, 1 if damage == "exit" else 0,
                             ("missing_test",) if damage == "mandatory" else ())


@pytest.mark.parametrize("backend", ["rot_fd", "rot_fem"])
@pytest.mark.parametrize("damage", ["modified", "corrupt", "null"])
def test_pv06_native_evidence_damage_rejected(complete, backend, damage):
    root, identity = complete
    path = root / "p2" / f"{backend}.q_neg.rz.h5"
    with h5py.File(path, "w") as handle:
        handle["phi"] = [0., 1.]
    digest = suites.sha256(path)
    rows = gate.read_json(root / "p2/summary.json")
    row = next(row for row in rows if row["case"] == f"PV-06.floating_q_{backend}.+Q")
    row["artifacts"]["-Q_native_rz"] = None if damage == "null" else digest
    write(root / "p2/summary.json", rows)
    if damage == "modified":
        with h5py.File(path, "r+") as handle:
            handle["phi"][0] = 9.
    elif damage == "corrupt":
        path.write_bytes(b"not HDF5")
    # Even a new stage inventory must not hide a stale per-result hash.
    seal(root, identity, "p2")
    with pytest.raises((ValueError, OSError), match=None if damage == "corrupt" else "unbound supporting artifact -Q_native_rz"):
        gate.verify_release(root)


def test_junit_success(tmp_path):
    path = tmp_path / "junit.xml"
    junit(path, ("one", "two"))
    assert suites.inspect_junit(path, 0, ("one", "two"))["executed"] == 2


def synthetic_supplement(kind):
    sphere = gate.read_json(gate.ROOT / "validation/fieldsolver/spherical_capacitor_policy.json")
    policy = sphere if kind == "spherical" else gate.read_json(
        gate.ROOT / "validation/fieldsolver/elmer_comparison_policy.json")
    data = {"status": "PASS", "levels": [], "checks": []}
    if kind != "spherical":
        data.update(cases=list(policy["cases"]),
                    external_mesh_scale=1.0 if kind == "elmer_matching" else 0.9)
    def add(name, **extra):
        data["checks"].append({"case": name, "status": "PASS", **extra})
    for case in (("spherical",) if kind == "spherical" else policy["cases"]):
        sizes = sphere["mesh_sizes_m"] if case == "spherical" else policy["cases"][case]["mesh_sizes_m"]
        limits = sphere["finest_limits"] if case == "spherical" else policy["finest_limits"][case]
        for order in (1, 2):
            for size in sizes:
                values = {key: 1e-12 * size ** 2 for key in
                          set(limits[str(order)]) | set(policy["convergence_min_orders"])}
                row = {"mesh_size_m": size}
                if kind == "spherical":
                    row.update(element_order=order, metrics=values,
                               spheres=[{"charge_C": 1., "reference_charge_C": 1.}])
                else:
                    row.update(case=case, order=order, icarion=values, elmer=values,
                               parity={**{key: 0. for key in policy["parity_limits"]},
                                       "interior_sample_fraction": 1.})
                    label = f"{case}.P{order}.h{size:g}"
                    add(label + ".coverage")
                    if kind == "elmer_matching":
                        add(label + ".parity")
                data["levels"].append(row)
            for solver in (("metrics",) if kind == "spherical" else ("icarion", "elmer")):
                prefix = f"P{order}" if kind == "spherical" else f"{case}.P{order}.{solver}"
                add(prefix + (".finest" if kind == "spherical" else ".analytical"))
                if case != "plate":
                    for metric in policy["convergence_min_orders"]:
                        add(prefix + f".{metric}.convergence")
            if kind == "spherical":
                add(f"P{order}.flux_quadrature", refined={"spheres": [
                    {"charge_C": 1., "reference_charge_C": 1.}]})
    return data


def seal(root, identity, name):
    write(root / f"{name}.receipt.json", {
        "schema_version": gate.VERSION, "stage": name, "returncode": 0,
        "identity_start": identity, "identity_end": identity,
        "artifacts": gate.artifact_inventory(root / name),
        **({"source_before_build": identity["source"], "process_returncodes": [0, 0]}
           if name == "build" else {})})


@pytest.fixture
def complete(tmp_path, monkeypatch):
    root = tmp_path
    for name in ("fieldsolver", "icarion_main"):
        path = root / "compiled/src" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(name.encode())
    source = {"commit": "a" * 40, "dirty": False, "status": "", "files": {}, "digest": "b" * 64}
    monkeypatch.setattr(gate, "source_identity", lambda: copy.deepcopy(source))
    identity = {"schema_version": gate.VERSION, "run_id": "synthetic-only",
                "source": source, "binaries": gate.binaries(root / "compiled"), "diagnostic": False}
    paths = {}
    for name in ("ElmerGrid", "ElmerSolver"):
        path = root / name
        path.write_bytes(name.encode())
        paths[name] = path
    identity["external_executables"] = gate.external_executable_identity(paths)
    write(root / "identity.json", identity)
    write(root / "source_before_build.json", source)
    for stage in gate.STAGES:
        (root / stage).mkdir()
    (root / "build/log").write_text("synthetic build")
    for suite in ("cpp", "python"):
        names = ("FieldSolverContracts", "FieldSolverEinzelLensExample") if suite == "cpp" else ("test_one",)
        directory = root / suite
        junit(directory / "junit.xml", names)
        (directory / "console.log").write_text("100% tests passed; 251 passed in 34s")
        write(directory / "discovery.json", {"tests": [{"name": name} for name in names]})
        write(directory / "receipt.json", {
            "schema_version": suites.SCHEMA_VERSION, "suite": suite, "identity": identity,
            "returncode": 0, "mandatory_tests": list(names) if suite == "cpp" else [],
            "observed": suites.inspect_junit(directory / "junit.xml", 0),
            "report": {"path": "junit.xml", "sha256": suites.sha256(directory / "junit.xml")},
            "log": {"path": "console.log", "sha256": suites.sha256(directory / "console.log")}})
    inventory = gate.read_json(gate.INVENTORY)["stages"]
    for stage in ("p1", "p2", "closure"):
        artifact = root / stage / "field.h5"
        with h5py.File(artifact, "w") as handle:
            handle["synthetic"] = [1., 2.]
        digest = suites.sha256(artifact)
        rows = []
        for name, spec in inventory[stage].items():
            values = dict.fromkeys(spec["metrics"], 0.)
            values.update(spec["limits"])
            rows.append({"case": name, "status": "DIAG" if spec["diagnostic"] else "PASS",
                         "metrics": values, "limits": spec["limits"],
                         "artifacts": dict.fromkeys(spec["artifacts"], digest)})
        write(root / stage / ("p2_b_summary.json" if stage == "closure" else "summary.json"),
              {"results": rows} if stage == "closure" else rows)
    closure_path = root / "closure/p2_b_summary.json"
    closure = gate.read_json(closure_path)
    candidate = "P2_FULL_PHYSICS_PROMOTION_CANDIDATE"
    closure["decision"] = candidate
    write(root / "closure/p2_b_manifest.json",
          {"decision": candidate, "release_verdict": "P2_B_CLOSURE_PASS"})
    write(root / "closure/release_evidence.json",
          {"p2_classification": candidate, "release_verdict": "P2_B_CLOSURE_PASS"})
    for stage in ("p1", "p2"):
        for row in gate.read_json(root / stage / "summary.json"):
            row["case"] = ("P1-compatibility." if stage == "p1" else "") + row["case"]
            closure["results"].append(row)
    write(closure_path, closure)
    report = {"status": "PASS", "source_start": {"commit": source["commit"], "status": ""},
              "source_end": {"commit": source["commit"], "status": ""},
              "fieldsolver_sha256": identity["binaries"]["fieldsolver"], "campaigns": []}
    for kind in ("spherical", "elmer_matching", "elmer_separate"):
        data = synthetic_supplement(kind)
        if kind != "spherical":
            hashes = {name: entry["sha256"] for name, entry in identity["external_executables"].items()}
            data["inputs"] = hashes
            for level in data["levels"]:
                level["external_metadata"] = {"artifacts": hashes}
        path = root / "supplement" / kind / "summary.json"
        write(path, data)
        report["campaigns"].append({"name": kind, "status": "PASS", "returncode": 0,
                                    "checks": len(data["checks"]), "summary_sha256": suites.sha256(path)})
    write(root / "supplement/summary.json", report)
    for stage in gate.STAGES:
        seal(root, identity, stage)
    return root, identity


def test_complete_synthetic_release_is_accepted(complete):
    root, _ = complete
    assert gate.verify_release(root) == gate.PASS


@pytest.mark.parametrize("filename,key", [
    ("p2_b_summary.json", "decision"), ("p2_b_manifest.json", "decision"),
    ("p2_b_manifest.json", "release_verdict"),
    ("release_evidence.json", "p2_classification"), ("release_evidence.json", "release_verdict")])
@pytest.mark.parametrize("damage", ["failed", "missing_key", "malformed_value", "missing_file", "malformed_json"])
def test_closure_decisions_must_all_succeed(complete, filename, key, damage):
    root, identity = complete
    path = root / "closure" / filename
    report = gate.read_json(path)
    if damage == "missing_file":
        path.unlink()
    elif damage == "malformed_json":
        path.write_text("{broken")
    else:
        if damage == "missing_key":
            del report[key]
        else:
            report[key] = "P2_B_CLOSURE_FAIL" if damage == "failed" else {"status": "PASS"}
        write(path, report)
    seal(root, identity, "closure")  # Correct hashes must not hide a failed decision.
    with pytest.raises(ValueError, match="closure decision"):
        gate.verify_release(root)


@pytest.mark.parametrize("campaign", ["elmer_matching", "elmer_separate"])
@pytest.mark.parametrize("executable", ["ElmerGrid", "ElmerSolver"])
@pytest.mark.parametrize("location", ["inputs", "level"])
def test_elmer_hash_mismatch_cannot_approve_release(complete, campaign, executable, location):
    root, identity = complete
    path = root / "supplement" / campaign / "summary.json"
    data = gate.read_json(path)
    hashes = data["inputs"] if location == "inputs" else data["levels"][0]["external_metadata"]["artifacts"]
    hashes[executable] = "f" * 64
    write(path, data)
    report_path = root / "supplement/summary.json"
    report = gate.read_json(report_path)
    next(row for row in report["campaigns"] if row["name"] == campaign)["summary_sha256"] = suites.sha256(path)
    write(report_path, report)
    seal(root, identity, "supplement")
    with pytest.raises(ValueError, match=f"unexpected {executable}"):
        gate.verify_release(root)


@pytest.mark.parametrize("executable", ["ElmerGrid", "ElmerSolver"])
def test_elmer_binary_changed_after_run_start(complete, executable):
    root, identity = complete
    Path(identity["external_executables"][executable]["path"]).write_bytes(b"changed")
    with pytest.raises(ValueError, match="Elmer executable changed"):
        gate.verify_release(root)


def test_runner_records_elmer_identity_before_build(tmp_path, monkeypatch):
    from types import SimpleNamespace

    import run_release_acceptance as runner

    monkeypatch.setattr(runner, "ROOT", tmp_path)
    monkeypatch.setattr(runner, "source_identity", lambda: {"dirty": False})
    paths = {}
    for name in ("ElmerGrid", "ElmerSolver"):
        paths[name] = tmp_path / name
        paths[name].write_bytes(name.encode())
    monkeypatch.setattr(runner.shutil, "which", lambda name: str(paths[name]))
    output = tmp_path / "validation/runs/new"
    expected = gate.external_executable_identity(paths)
    def execute(command, log):
        if command[0] == "cmake":
            assert gate.read_json(output / "external_executables_start.json") == expected
            return 1  # Stop at the first build command; no campaign or build executes.
        return 0
    monkeypatch.setattr(runner, "execute", execute)
    args = SimpleNamespace(output_dir=output, diagnostic=False, jobs=1,
                           elmergrid="ElmerGrid", elmersolver="ElmerSolver", elmer_modules=None)
    assert runner.run(args) == 1
    evidence = gate.read_json(output / "release_evidence.json")
    assert evidence["external_executables"] == expected
    assert evidence["release_verdict"] == gate.FAIL


@pytest.mark.parametrize("damage", ["FAIL", "NOT_RUN", "SKIP", "unknown", "missing", "duplicate",
                                     "nan", "inf", "metric", "artifact", "threshold", "limits"])
def test_invalid_physics_never_approves_release(complete, damage):
    root, identity = complete
    path = root / "p2/summary.json"
    rows = gate.read_json(path)
    row = next(r for r in rows if r["case"] == "PV-02.tet_fem")
    if damage in ("FAIL", "NOT_RUN", "SKIP", "unknown"):
        row["status"] = damage
    elif damage == "missing":
        rows.remove(row)
    elif damage == "duplicate":
        rows.append(row)
    elif damage in ("nan", "inf", "threshold"):
        row["metrics"]["E_rel_L2"] = float(damage) if damage != "threshold" else 1e30
    elif damage == "metric":
        del row["metrics"]["E_rel_L2"]
    elif damage == "artifact":
        row["artifacts"] = {}
    else:
        row["limits"]["E_rel_L2"] = 1e30
    write(path, rows)
    seal(root, identity, "p2")  # Defeat hash-only acceptance deliberately.
    with pytest.raises(ValueError):
        gate.verify_release(root)


@pytest.mark.parametrize("damage", ["commit", "source", "binary", "policy", "run", "missing",
                                     "corrupt_hdf5", "dirty", "diagnostic"])
def test_invalid_provenance_never_approves_release(complete, damage):
    root, identity = complete
    if damage in ("commit", "source", "policy", "run"):
        path = root / "p2.receipt.json"
        receipt = gate.read_json(path)
        altered = receipt["identity_start"]
        if damage == "commit":
            altered["source"]["commit"] = "wrong"
        elif damage == "source":
            altered["source"]["digest"] = "different dirty tree at same HEAD"
        elif damage == "policy":
            altered["source"]["files"]["thresholds"] = {"sha256": "wrong"}
        else:
            altered["run_id"] = "old-run"
        write(path, receipt)
    elif damage == "binary":
        (root / "compiled/src/fieldsolver").write_bytes(b"changed")
    elif damage == "missing":
        (root / "p2/field.h5").unlink()
    elif damage == "corrupt_hdf5":
        (root / "p2/field.h5").write_bytes(b"not HDF5")
        seal(root, identity, "p2")
    else:
        if damage == "dirty":
            identity["source"]["dirty"] = True
        else:
            identity["diagnostic"] = True
        write(root / "identity.json", identity)
    with pytest.raises((ValueError, OSError)):
        gate.verify_release(root)


@pytest.mark.parametrize("damage", ["missing", "FAIL", "NOT_RUN", "DIAGNOSTIC_PASS", "incomplete",
                                     "binary", "threshold", "checks"])
def test_invalid_supplement_never_approves_release(complete, damage):
    root, identity = complete
    path = root / "supplement/summary.json"
    report = gate.read_json(path)
    if damage == "missing":
        path.unlink()
    else:
        if damage in ("FAIL", "NOT_RUN", "DIAGNOSTIC_PASS"):
            report["status"] = damage
        elif damage == "incomplete":
            report["campaigns"].pop()
        elif damage == "binary":
            report["fieldsolver_sha256"] = "wrong"
        else:
            campaign = root / "supplement/spherical/summary.json"
            data = gate.read_json(campaign)
            if damage == "checks":
                data["checks"].pop()
            else:
                data["levels"][-1]["metrics"]["E_rel_L2"] = 1e30
            write(campaign, data)
            report["campaigns"][0]["summary_sha256"] = suites.sha256(campaign)
        write(path, report)
    seal(root, identity, "supplement")
    with pytest.raises((ValueError, OSError)):
        gate.verify_release(root)


def test_inventory_covers_existing_release_contracts():
    from run_fieldsolver_physical_validation import RELEASE_EXPECTED_SUBCASES
    from run_p2_b_evidence import FUNCTIONAL_CASES, PHYSICAL_EXPECTED, PV10_REQUIRED_CASES

    inventory = gate.read_json(gate.INVENTORY)["stages"]
    assert set(RELEASE_EXPECTED_SUBCASES) | set(PHYSICAL_EXPECTED) | set(PV10_REQUIRED_CASES) <= inventory["p2"].keys()
    assert set(FUNCTIONAL_CASES) <= inventory["closure"].keys()
    assert set(inventory["p1"]) == {n for n in inventory["p2"] if n.startswith(("PV-01.", "PV-05.", "PV-07."))}


@pytest.mark.parametrize("damage", ["failed", "skip", "missing", "malformed", "zero", "exit",
                                     "mandatory", "wrong_run", "earlier_failure"])
def test_invalid_test_suites_never_approve_release(complete, damage):
    root, identity = complete
    path = root / "cpp/receipt.json"
    receipt = gate.read_json(path)
    report = root / "cpp/junit.xml"
    if damage in ("failed", "skip"):
        junit(report, ("FieldSolverContracts", "FieldSolverEinzelLensExample"),
              failure=damage == "failed", skipped=damage == "skip")
    elif damage == "missing":
        report.unlink()
    elif damage == "malformed":
        report.write_text("100% tests passed; 1 failed, 251 passed in 34s")
    elif damage == "zero":
        junit(report, ())
    elif damage == "exit":
        receipt["returncode"] = 1
    elif damage == "mandatory":
        junit(report, ("FieldSolverContracts",))
    elif damage == "wrong_run":
        receipt["identity"]["run_id"] = "historical"
    else:
        earlier = gate.read_json(root / "p1.receipt.json")
        earlier["returncode"] = 1
        write(root / "p1.receipt.json", earlier)
    if report.exists():
        receipt["report"]["sha256"] = suites.sha256(report)
    write(path, receipt)
    seal(root, identity, "cpp")
    with pytest.raises(ValueError):
        gate.verify_release(root)


def test_dirty_diagnostic_success_is_not_release_pass(complete, monkeypatch):
    root, identity = complete
    identity["diagnostic"] = True
    identity["source"].update(dirty=True, status=" M validation/script.py")
    monkeypatch.setattr(gate, "source_identity", lambda: identity["source"])
    write(root / "identity.json", identity)
    write(root / "source_before_build.json", identity["source"])
    for suite in ("cpp", "python"):
        path = root / suite / "receipt.json"
        receipt = gate.read_json(path)
        receipt["identity"] = identity
        write(path, receipt)
    path = root / "supplement/summary.json"
    report = gate.read_json(path)
    report["status"] = "DIAGNOSTIC_PASS"
    report["source_start"]["status"] = report["source_end"]["status"] = identity["source"]["status"]
    write(path, report)
    for stage in gate.STAGES:
        seal(root, identity, stage)
    assert gate.verify_release(root, require_clean=False) == "ICARION_FIELDSOLVER_DIAGNOSTIC_PASS"
    with pytest.raises(ValueError):
        gate.verify_release(root)


def test_suite_runner_preserves_actual_failure(tmp_path, monkeypatch):
    from types import SimpleNamespace

    def fail(command, **kwargs):
        path = Path(next(arg.split("=", 1)[1] for arg in command if arg.startswith("--junitxml=")))
        junit(path)
        kwargs["stdout"].write("1 failed, 251 passed in 34s\n")
        return SimpleNamespace(returncode=1)
    monkeypatch.setattr(suites.subprocess, "run", fail)
    output = tmp_path / "new"
    assert suites.run_suite("python", tmp_path, output, {"run_id": "test"}) == 1
    assert gate.read_json(output / "receipt.json")["returncode"] == 1
    with pytest.raises(ValueError):
        suites.read_receipt(output / "receipt.json")
    with pytest.raises(FileExistsError):
        suites.run_suite("python", tmp_path, output, {"run_id": "test"})


@pytest.mark.parametrize("failure", ["dirty", "dependency", "elmer"])
def test_orchestrator_early_failure_cannot_publish(tmp_path, monkeypatch, failure):
    from types import SimpleNamespace

    import run_release_acceptance as runner

    monkeypatch.setattr(runner, "ROOT", tmp_path)
    monkeypatch.setattr(runner, "source_identity", lambda: {"dirty": failure == "dirty"})
    calls = []
    def execute(command, log):
        calls.append(command)
        assert command[1] == "-c"  # No build, test or physical process is launched.
        return 1 if failure == "dependency" else 0
    monkeypatch.setattr(runner, "execute", execute)
    monkeypatch.setattr(runner.shutil, "which", lambda _: None)
    args = SimpleNamespace(output_dir=tmp_path / "validation/runs/one", diagnostic=False,
                           elmergrid="absent", elmersolver="absent", elmer_modules=None)
    assert runner.run(args) == 1
    assert gate.read_json(args.output_dir / "release_evidence.json")["release_verdict"] == gate.FAIL
    assert len(calls) == (0 if failure == "dirty" else 1)
    with pytest.raises(FileExistsError):
        runner.run(args)
