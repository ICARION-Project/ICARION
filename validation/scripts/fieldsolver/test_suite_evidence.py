# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Fail-closed JUnit evidence for a single, locally executed release test suite.

Console output is retained for people, never parsed for acceptance. This module
does not approve a release: the release gate must additionally bind the receipt
to its source/build/run inventory.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

SCHEMA_VERSION = 1
ROOT = Path(__file__).resolve().parents[3]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def inspect_junit(path: Path, returncode: int, mandatory: tuple[str, ...] = ()) -> dict:
    """Require actual successful execution, consistent counts and zero skips.

    Both pytest's testsuites/testsuite and CTest's testsuite documents are
    accepted. Release suites have no skip allowlist: an unavailable mandatory
    capability must fail explicitly, not masquerade as successful coverage.
    """
    if type(returncode) is not int or returncode != 0:
        raise ValueError(f"test process did not succeed: {returncode!r}")
    try:
        root = ET.parse(path).getroot()
    except (OSError, ET.ParseError) as exc:
        raise ValueError(f"missing or malformed JUnit report: {path}") from exc
    if root.tag not in ("testsuite", "testsuites"):
        raise ValueError("unsupported JUnit root")
    cases = list(root.iter("testcase"))
    if not cases:
        raise ValueError("zero tests executed")
    identities = [(c.get("classname", ""), c.get("name")) for c in cases]
    if any(not name for _, name in identities) or len(set(identities)) != len(identities):
        raise ValueError("missing or duplicate JUnit test identity")
    if any(list(root.iter(tag)) for tag in ("failure", "error", "skipped")):
        raise ValueError("JUnit reports failures, errors or skipped tests")
    # CTest also records notrun/disabled in the testcase status attribute.
    if any(c.get("status", "run") not in ("run", "passed") for c in cases):
        raise ValueError("JUnit contains a test that was not executed successfully")
    for suite in root.iter():
        if suite.tag not in ("testsuite", "testsuites"):
            continue
        descendants = list(suite.iter("testcase"))
        for key, expected in (("tests", len(descendants)), ("failures", 0),
                              ("errors", 0), ("skipped", 0), ("disabled", 0)):
            value = suite.get(key)
            if value is None:
                if key == "tests" and suite.tag == "testsuite":
                    raise ValueError("JUnit suite is missing its test count")
                continue
            try:
                actual = int(value)
            except ValueError as exc:
                raise ValueError(f"invalid JUnit {key} count") from exc
            if actual != expected:
                raise ValueError(f"inconsistent JUnit {key} count: {actual} != {expected}")
    names = {name for _, name in identities}
    missing = set(mandatory) - names
    if missing:
        raise ValueError(f"mandatory CTests not executed: {sorted(missing)}")
    return {"executed": len(cases), "skipped": 0, "names": sorted(names)}


def read_receipt(path: Path, *, identity: dict | None = None) -> dict:
    """Revalidate files rather than trusting a stored PASS or stored count."""
    try:
        receipt = json.loads(path.read_text(encoding="utf-8"))
        if receipt["schema_version"] != SCHEMA_VERSION:
            raise ValueError("unsupported test receipt schema")
        if not isinstance(receipt["identity"], dict) or not receipt["identity"]:
            raise ValueError("missing test run identity")
        if identity is not None and receipt["identity"] != identity:
            raise ValueError("test source/build/run identity mismatch")
        if receipt["suite"] not in ("cpp", "python"):
            raise ValueError("unknown test suite")
        for key in ("report", "log", *(["subtest_accounting"] if "subtest_accounting" in receipt else [])):
            artifact = receipt[key]
            relative = Path(artifact["path"])
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError("test artifact must stay within its receipt directory")
            target = path.parent / relative
            if target.is_symlink() or sha256(target) != artifact["sha256"]:
                raise ValueError(f"test {key} hash mismatch")
        if "ctest_control" in receipt:
            control = receipt["ctest_control"]
            relative = Path(control["path"])
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError("CTest control receipt escapes output")
            target = path.parent / relative
            if target.is_symlink() or sha256(target) != control["sha256"]:
                raise ValueError("CTest control identity mismatch")
            inventory = json.loads(target.read_text())
            for name, record in inventory["files"].items():
                rel = Path(name)
                if rel.is_absolute() or ".." in rel.parts:
                    raise ValueError("Invalid CTest control path")
                copied = target.parent / rel
                if copied.is_symlink() or sha256(copied) != record["copied_sha256"]:
                    raise ValueError("CTest control metadata changed")
        mandatory = receipt["mandatory_tests"]
        if not isinstance(mandatory, list) or any(not isinstance(x, str) for x in mandatory):
            raise ValueError("malformed mandatory CTest inventory")
        if receipt["suite"] == "cpp" and not mandatory:
            raise ValueError("missing mandatory CTest inventory")
        observed = inspect_junit(path.parent / receipt["report"]["path"],
                                 receipt["returncode"], tuple(mandatory))
        if observed != receipt["observed"]:
            raise ValueError("test receipt counts do not match report")
        return receipt
    except (OSError, KeyError, TypeError, json.JSONDecodeError) as exc:
        raise ValueError(f"missing or malformed test receipt: {path}") from exc


def run_suite(suite: str, build: Path, output: Path, identity: dict) -> int:
    """Execute once in a new directory; even failures retain their actual code."""
    output.mkdir(parents=True, exist_ok=False)
    report = output / "junit.xml"
    log = output / "console.log"
    receipt = {"schema_version": SCHEMA_VERSION, "suite": suite,
               "identity": identity, "returncode": None, "mandatory_tests": [],
               "observed": None}
    code = 1
    try:
        if suite == "cpp":
            from ctest_control import prepare_control
            control = prepare_control(build, output / "ctest-control")
            receipt["ctest_control"] = {"path": "ctest-control/control-identity.json",
                                         "sha256": sha256(control / "control-identity.json")}
            discovery = subprocess.run(
                ["ctest", "--test-dir", str(control), "--show-only=json-v1"],
                cwd=ROOT, text=True, capture_output=True, check=True)
            (output / "discovery.json").write_text(discovery.stdout, encoding="utf-8")
            receipt["mandatory_tests"] = [
                test["name"] for test in json.loads(discovery.stdout)["tests"]]
            if not receipt["mandatory_tests"]:
                raise ValueError("CTest discovered no tests")
            command = ["ctest", "--test-dir", str(control), "--output-on-failure",
                       "--no-tests=error", "--output-junit", str(report)]
        elif suite == "python":
            command = [sys.executable, "-m", "pytest",
                       "validation/scripts/fieldsolver/tests",
                       "validation/scripts/tests/test_framework_contracts.py",
                       "validation/scripts/tests/test_validation_helpers.py", "-q",
                       f"--junitxml={report}"]
        else:
            raise ValueError(f"unknown suite: {suite}")
        receipt["command"] = command
        env = dict(os.environ, PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",
                   PYTHONDONTWRITEBYTECODE="1",
                   OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
        if suite == "python":
            # Child pytest invocations run outside ROOT and load the same plugin.
            # Never write pytest cache into the identity-protected source tree.
            env["PYTHONPATH"] = os.pathsep.join(
                [str(Path(__file__).resolve().parent), str(ROOT)] +
                ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
            env["PYTEST_ADDOPTS"] = env.get("PYTEST_ADDOPTS", "") + " -p no:cacheprovider"
            tool = build / "tests/integrator" / ("field_artifact_validate.exe" if os.name == "nt"
                                                else "field_artifact_validate")
            env["ICARION_FIELD_ARTIFACT_VALIDATOR"] = str(tool)
        with log.open("w", encoding="utf-8") as stream:
            process = subprocess.run(command, cwd=ROOT, env=env, stdout=stream,
                                     stderr=subprocess.STDOUT, check=False)
        receipt["returncode"] = process.returncode
        receipt["observed"] = inspect_junit(report, process.returncode,
                                           tuple(receipt["mandatory_tests"]))
        code = 0
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        receipt["error"] = str(exc)
        print(str(exc), file=sys.stderr)
    finally:
        for key, path in (("report", report), ("log", log)):
            if path.is_file():
                receipt[key] = {"path": path.name, "sha256": sha256(path)}
        ledger = report.with_suffix(report.suffix + '.subtests.json')
        if ledger.is_file():
            receipt["subtest_accounting"] = {"path": ledger.name, "sha256": sha256(ledger)}
        (output / "receipt.json").write_text(
            json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return code


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("cpp", "python"), required=True)
    parser.add_argument("--build-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--identity", type=Path, required=True)
    args = parser.parse_args()
    return run_suite(args.suite, args.build_dir.resolve(), args.output_dir.resolve(),
                     json.loads(args.identity.read_text(encoding="utf-8")))


if __name__ == "__main__":
    raise SystemExit(main())
