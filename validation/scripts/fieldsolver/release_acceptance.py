# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Versioned, fail-closed release evidence verification (no physics execution)."""
from __future__ import annotations

import hashlib
import json
import math
import subprocess
from pathlib import Path

import h5py
from test_suite_evidence import read_receipt, sha256

ROOT = Path(__file__).resolve().parents[3]
INVENTORY = ROOT / "validation/fieldsolver/release_evidence_inventory.json"
PASS = "ICARION_FIELDSOLVER_V1_2_RELEASE_PASS"
FAIL = "ICARION_FIELDSOLVER_V1_2_RELEASE_FAIL"
VERSION = 1
STAGES = ("build", "cpp", "python", "p1", "p2", "supplement", "closure")


def read_json(path):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key: {key}")
            result[key] = value
        return result
    return json.loads(Path(path).read_text(encoding="utf-8"), object_pairs_hook=unique)


def source_identity():
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT)
    names = set(git("ls-files", "-z").split(b"\0"))
    names.update(git("ls-files", "--others", "--exclude-standard", "-z").split(b"\0"))
    files = {}
    for raw in sorted(names - {b""}):
        name = raw.decode("utf-8")
        path = ROOT / name
        if path.is_symlink():
            files[name] = {"link": str(path.readlink())}
        elif path.is_file():
            files[name] = {"sha256": sha256(path), "mode": path.stat().st_mode & 0o777}
        else:
            files[name] = {"missing": True}
    status = git("status", "--porcelain", "--untracked-files=all").decode().strip()
    return {"commit": git("rev-parse", "HEAD").decode().strip(), "dirty": bool(status),
            "status": status, "files": files,
            "digest": hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()}


def binaries(build):
    result = {name: sha256(build / "src" / name) for name in ("fieldsolver", "icarion_main")}
    # Bind CTest executables and locally built libraries, not just the two CLIs.
    for directory in (build / "tests", build / "src"):
        for path in sorted(directory.rglob("*")):
            if path.is_file() and (path.stat().st_mode & 0o111 or ".so" in path.name):
                result[str(path.relative_to(build))] = sha256(path)
    return result


def artifact_inventory(root):
    result = {}
    for path in sorted(root.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"symlink in evidence: {path}")
        if path.is_file():
            result[str(path.relative_to(root))] = sha256(path)
    return result


def check_hdf5(path):
    """Read every dataset, including compressed chunks; opening alone is insufficient."""
    with h5py.File(path, "r") as handle:
        def visit(_name, obj):
            if isinstance(obj, h5py.Dataset):
                if obj.shape is None:
                    return
                if obj.ndim == 0:
                    obj[()]
                else:
                    for start in range(0, obj.shape[0], 32):
                        obj[start:start + 32]
        handle.visititems(visit)


def verify_stage(root, stage, identity):
    receipt = read_json(root / f"{stage}.receipt.json")
    if receipt.get("schema_version") != VERSION or receipt.get("stage") != stage:
        raise ValueError(f"{stage}: incompatible stage receipt")
    if receipt.get("identity_start") != identity or receipt.get("identity_end") != identity:
        raise ValueError(f"{stage}: source/build/run mismatch")
    if type(receipt.get("returncode")) is not int or receipt["returncode"] != 0:
        raise ValueError(f"{stage}: unsuccessful process")
    if stage == "build" and (
        receipt.get("source_before_build") != identity["source"]
        or read_json(root / "source_before_build.json") != identity["source"]
        or receipt.get("process_returncodes") != [0, 0]
    ):
        raise ValueError("build: missing successful fresh-build provenance")
    recorded = receipt.get("artifacts")
    actual = artifact_inventory(root / stage)
    if not recorded or recorded != actual:
        raise ValueError(f"{stage}: missing, added or changed artifacts")
    for name in actual:
        if Path(name).suffix.lower() in (".h5", ".hdf5"):
            check_hdf5(root / stage / name)
    return receipt


def finite_metrics(metrics):
    if not isinstance(metrics, dict) or not metrics:
        raise ValueError("missing numeric metrics")
    for name, value in metrics.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError(f"non-finite or nonnumeric metric: {name}")


def indexed(rows):
    if not isinstance(rows, list):
        raise ValueError("expected result list")
    result = {}
    for row in rows:
        if not isinstance(row, dict) or not isinstance(row.get("case"), str):
            raise ValueError("malformed result row")
        name = row["case"]
        if name in result:
            raise ValueError(f"duplicate case: {name}")
        result[name] = row
    return result


def check_bound(value, limit, comparator, label):
    if not math.isfinite(value) or not math.isfinite(limit):
        raise ValueError(f"{label}: non-finite bound/value")
    valid = {"max": value <= limit, "min": value >= limit, "equal": value == limit}
    if comparator not in valid or not valid[comparator]:
        raise ValueError(f"{label}: numerical acceptance criterion failed")


def validate_rows(rows, stage, artifact_hashes, *, diagnostic=False):
    """Inventory fixes required shapes, policy owns PV comparator semantics.

    The inventory snapshots existing reported limits, not new scientific limits.
    Ordinary PV limits are cross-checked against the existing policy. Explicit
    runner-local gates (PV08 and P2 closure) retain their existing semantics.
    """
    from physical_validation import load_thresholds
    from run_fieldsolver_physical_validation import threshold_key_for_case

    inventory = read_json(INVENTORY)
    if inventory["schema_version"] != VERSION:
        raise ValueError("unsupported mandatory inventory")
    specs = inventory["stages"][stage]
    by_case = indexed(rows)
    missing = {name for name, spec in specs.items() if not spec["diagnostic"]} - by_case.keys()
    if missing or by_case.keys() - specs.keys():
        raise ValueError(f"{stage}: missing/unknown cases: {sorted(missing)}, "
                         f"{sorted(by_case.keys() - specs.keys())}")
    policy = load_thresholds()
    for name, row in by_case.items():
        spec = specs[name]
        required_status = "DIAG" if spec["diagnostic"] else "PASS"
        if row.get("status") != required_status:
            raise ValueError(f"{name}: expected {required_status}")
        metrics = row.get("metrics")
        finite_metrics(metrics)
        if set(spec["metrics"]) - metrics.keys():
            raise ValueError(f"{name}: missing required metrics")
        if row.get("limits", {}) != spec["limits"]:
            raise ValueError(f"{name}: missing or changed limits")
        artifacts = row.get("artifacts", {})
        if not isinstance(artifacts, dict) or set(spec["artifacts"]) - artifacts.keys():
            raise ValueError(f"{name}: missing required artifacts")
        for key in spec["artifacts"]:
            value = artifacts[key]
            # Physical runners record hashes; closure rows record repo paths.
            if value not in artifact_hashes:
                path = ROOT / str(value)
                if not path.is_file() or sha256(path) not in artifact_hashes:
                    raise ValueError(f"{name}: unbound supporting artifact {key}")
        case_policy = (policy[threshold_key_for_case(policy, name)]
                       if name.startswith("PV-") else {})
        for metric, limit in spec["limits"].items():
            comparator = "max"
            if metric in case_policy and not name.startswith("PV-08."):
                canonical = case_policy[metric]
                if canonical.limit != limit or not canonical.gated:
                    raise ValueError(f"{name}: inventory disagrees with physical policy")
                comparator = canonical.comparator
            elif name.startswith("PV-08."):
                comparator = "min" if ("order" in metric or metric.endswith("_pass")
                                       or metric == "usable_level_count") else "max"
            elif metric in ("minimum_barycentric_coordinate", "completed", "source_clean"):
                comparator = "min"
            # Existing implementation allows 1e-15 roundoff while reporting 0.
            if name == "P2-B.accuracy.quadrupole_trajectory.refinement":
                limit = 1e-15
            if diagnostic and name == "P2-B.functional.process_and_provenance" and metric == "source_clean":
                continue  # Never allowed through the release-PASS entry point.
            check_bound(metrics[metric], limit, comparator, f"{name}.{metric}")


def verify_test(root, suite, identity):
    receipt = read_receipt(root / suite / "receipt.json", identity=identity)
    if receipt["suite"] != suite:
        raise ValueError("test suite identity mismatch")
    if suite == "cpp":
        discovered = read_json(root / suite / "discovery.json")
        names = [test["name"] for test in discovered["tests"]]
        if receipt["mandatory_tests"] != names:
            raise ValueError("CTest discovery inventory mismatch")
        mandatory = {"FieldSolverContracts", "FieldSolverEinzelLensExample"}
        if not mandatory <= set(names):
            raise ValueError("mandatory FieldSolver CTests missing from build")


def external_executable_identity(paths):
    if not isinstance(paths, dict) or set(paths) != {"ElmerGrid", "ElmerSolver"}:
        raise ValueError("missing Elmer executable identities")
    return {name: {"path": str(Path(path).resolve()), "sha256": sha256(Path(path))}
            for name, path in paths.items()}


def verify_external_executables(identity):
    expected = identity.get("external_executables")
    if not isinstance(expected, dict) or set(expected) != {"ElmerGrid", "ElmerSolver"}:
        raise ValueError("missing Elmer executable identities")
    try:
        actual = external_executable_identity({name: entry["path"] for name, entry in expected.items()})
    except (KeyError, TypeError, OSError) as exc:
        raise ValueError("malformed or unavailable Elmer executable identity") from exc
    if actual != expected:
        raise ValueError("Elmer executable changed since run start")
    return expected


def verify_closure_decisions(root):
    candidate = "P2_FULL_PHYSICS_PROMOTION_CANDIDATE"
    contracts = {
        "p2_b_summary.json": {"decision": candidate},
        "p2_b_manifest.json": {"decision": candidate, "release_verdict": "P2_B_CLOSURE_PASS"},
        "release_evidence.json": {"p2_classification": candidate, "release_verdict": "P2_B_CLOSURE_PASS"},
    }
    for name, required in contracts.items():
        try:
            report = read_json(root / name)
        except (OSError, ValueError) as exc:
            raise ValueError(f"missing or malformed closure decision: {name}") from exc
        if not isinstance(report, dict) or any(report.get(key) != value for key, value in required.items()):
            raise ValueError(f"unsuccessful or inconsistent closure decision: {name}")


def verify_release(root, *, require_clean=True):
    identity = read_json(root / "identity.json")
    if identity.get("schema_version") != VERSION or not identity.get("run_id"):
        raise ValueError("missing/incompatible validation run identity")
    if require_clean and (identity["source"]["dirty"] or identity.get("diagnostic")):
        raise ValueError("dirty/diagnostic run cannot approve a release")
    if identity["source"] != source_identity() or identity["binaries"] != binaries(root / "compiled"):
        raise ValueError("current source or executable differs from executed identity")
    verify_external_executables(identity)
    for stage in STAGES:
        verify_stage(root, stage, identity)
    for suite in ("cpp", "python"):
        verify_test(root, suite, identity)
    available = set(identity["binaries"].values())
    available.update(item["sha256"] for item in identity["source"]["files"].values()
                     if "sha256" in item)
    for stage in STAGES:
        available.update(read_json(root / f"{stage}.receipt.json")["artifacts"].values())
    for stage in ("p1", "p2"):
        validate_rows(read_json(root / stage / "summary.json"), stage, available)
    verify_closure_decisions(root / "closure")
    closure = read_json(root / "closure/p2_b_summary.json")["results"]
    closure_by_case = indexed(closure)
    imported = set()
    for stage in ("p1", "p2"):
        for original in read_json(root / stage / "summary.json"):
            name = ("P1-compatibility." if stage == "p1" else "") + original["case"]
            imported.add(name)
            copy = dict(closure_by_case.get(name, {}))
            copy.pop("evidence_root", None)
            copy["case"] = original["case"]
            if copy != original:
                raise ValueError(f"closure changed or omitted imported evidence: {name}")
    if set(closure_by_case) - imported - read_json(INVENTORY)["stages"]["closure"].keys():
        raise ValueError("unexpected closure evidence")
    validate_rows([row for row in closure if row["case"].startswith("P2-B.")],
                  "closure", available, diagnostic=not require_clean)
    verify_supplement(root / "supplement", identity, diagnostic=not require_clean)
    return PASS if require_clean else "ICARION_FIELDSOLVER_DIAGNOSTIC_PASS"


def verify_supplement(root, identity, *, diagnostic=False):
    from run_fem_release_supplement import validate_summary

    expected_external = verify_external_executables(identity)
    report = read_json(root / "summary.json")
    source = {"commit": identity["source"]["commit"], "status": identity["source"]["status"]}
    expected_status = "DIAGNOSTIC_PASS" if diagnostic else "PASS"
    if (report.get("status") != expected_status or report.get("source_start") != source
            or report.get("source_end") != source
            or report.get("fieldsolver_sha256") != identity["binaries"]["fieldsolver"]):
        raise ValueError("supplement status/source/executable mismatch")
    campaigns = report.get("campaigns", [])
    names = [row.get("name") for row in campaigns]
    if names != ["spherical", "elmer_matching", "elmer_separate"]:
        raise ValueError("missing or duplicate supplement campaigns")
    for row in campaigns:
        path = root / row["name"] / "summary.json"
        if row.get("returncode") != 0 or row.get("status") != "PASS" or row.get("summary_sha256") != sha256(path):
            raise ValueError("failed or modified supplement campaign")
        data = read_json(path)
        if row["name"] in ("elmer_matching", "elmer_separate"):
            for name, executable in expected_external.items():
                if data.get("inputs", {}).get(name) != executable["sha256"]:
                    raise ValueError(f"{row['name']}: unexpected {name} input hash")
                for level in data.get("levels", []):
                    used = level.get("external_metadata", {}).get("artifacts", {}).get(name)
                    if used != executable["sha256"]:
                        raise ValueError(f"{row['name']}: unexpected {name} solve hash")
        validate_summary(data)
        expected_count = {"spherical": 8, "elmer_matching": 88, "elmer_separate": 58}[row["name"]]
        checks = indexed(data["checks"])
        if len(checks) != expected_count or row.get("checks") != expected_count:
            raise ValueError("incomplete supplement check inventory")
        # Full policy-based re-evaluation is performed separately from PASS flags.
        validate_supplement_metrics(row["name"], data)


def validate_supplement_metrics(kind, data):
    from physical_validation import observed_order_fit

    sphere = read_json(ROOT / "validation/fieldsolver/spherical_capacitor_policy.json")
    policy = (sphere if kind == "spherical" else
              read_json(ROOT / "validation/fieldsolver/elmer_comparison_policy.json"))
    cases = ("spherical",) if kind == "spherical" else tuple(policy["cases"])
    if kind != "spherical":
        expected_scale = 1.0 if kind == "elmer_matching" else 0.9
        if data.get("cases") != list(cases) or data.get("external_mesh_scale") != expected_scale:
            raise ValueError("wrong Elmer campaign geometry or mesh mode")
    expected_levels = 2 * sum(len(sphere["mesh_sizes_m"] if case == "spherical"
                                  else policy["cases"][case]["mesh_sizes_m"]) for case in cases)
    if len(data["levels"]) != expected_levels:
        raise ValueError("missing or unexpected supplement levels")
    expected = set()
    for case in cases:
        sizes = (sphere["mesh_sizes_m"] if case == "spherical" else
                 policy["cases"][case]["mesh_sizes_m"])
        limits = sphere["finest_limits"] if case == "spherical" else policy["finest_limits"][case]
        for order in (1, 2):
            rows = [r for r in data["levels"] if (
                r.get("element_order") == order if kind == "spherical" else
                r.get("case") == case and r.get("order") == order)]
            if [r["mesh_size_m"] for r in rows] != sizes:
                raise ValueError("incomplete supplement refinement levels")
            solvers = ("metrics",) if kind == "spherical" else ("icarion", "elmer")
            for solver in solvers:
                for row in rows:
                    finite_metrics(row[solver])
                for metric, limit in limits[str(order)].items():
                    check_bound(rows[-1][solver][metric], limit, "max", metric)
                prefix = f"P{order}" if kind == "spherical" else f"{case}.P{order}.{solver}"
                expected.add(prefix + (".finest" if kind == "spherical" else ".analytical"))
                if case != "plate":
                    for metric, minimum in policy["convergence_min_orders"].items():
                        errors = [r[solver][metric] for r in rows]
                        slope, fit = observed_order_fit(errors, sizes)
                        if not math.isfinite(fit) or not all(a > b for a, b in zip(errors, errors[1:])):
                            raise ValueError("invalid supplement convergence")
                        check_bound(slope, minimum, "min", metric)
                        expected.add(prefix + f".{metric}.convergence")
            if kind == "spherical":
                name = f"P{order}.flux_quadrature"
                check = indexed(data["checks"])[name]
                fine = check["refined"]["spheres"]
                coarse = rows[-1]["spheres"]
                if not fine or len(fine) != len(coarse):
                    raise ValueError("missing quadrature evidence")
                change = max(abs(a["charge_C"] - b["charge_C"]) / abs(a["reference_charge_C"])
                             for a, b in zip(coarse, fine))
                check_bound(change, policy["flux_quadrature_relative_change_max"], "max", name)
                expected.add(name)
            else:
                for row in rows:
                    label = f"{case}.P{order}.h{row['mesh_size_m']:g}"
                    finite_metrics(row["parity"])
                    check_bound(row["parity"]["interior_sample_fraction"],
                                policy["minimum_interior_sample_fraction"], "min", label)
                    expected.add(label + ".coverage")
                    if kind == "elmer_matching":
                        for metric, limit in policy["parity_limits"].items():
                            check_bound(row["parity"][metric], limit, "max", label)
                        expected.add(label + ".parity")
    if set(indexed(data["checks"])) != expected:
        raise ValueError("unexpected or missing supplement checks")
