# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Claim entitlement only; numeric criteria remain with existing verified owners."""

from __future__ import annotations

import hashlib
import json
import re
import os
import stat
from pathlib import Path

STATES = {
    "IMPLEMENTED",
    "NUMERICALLY_VERIFIED",
    "PHYSICALLY_VALIDATED",
    "NOT_ESTABLISHED",
    "DEFERRED",
}


# Reuse the existing artifact/evidence SSOT helpers, as scoped_collision_report does.
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fieldsolver"))
from artifact_contract import strict_json
from test_suite_evidence import sha256


def read_json(path):
    return strict_json(Path(path).read_text())


def _keys(value, expected):
    if not isinstance(value, dict) or set(value) != set(expected):
        raise ValueError("missing/unknown contract fields")


def _indexed(rows):
    if not isinstance(rows, list):
        raise ValueError("claim inventory must be a list")
    result = {}
    for row in rows:
        if not isinstance(row, dict) or not isinstance(row.get("id"), str) or row["id"] in result:
            raise ValueError("duplicate/malformed claim")
        result[row["id"]] = row
    return result


def _is_link(path):
    if path.is_symlink():
        return True
    if os.name == "nt" and path.exists():
        return bool(path.lstat().st_file_attributes & stat.FILE_ATTRIBUTE_REPARSE_POINT)
    return False


def _artifact(root, name, digest):
    if not isinstance(name, str) or not name or not isinstance(digest, str):
        raise ValueError("invalid artifact identity")
    relative = Path(name)
    if relative.is_absolute() or any(part in (".", "..") for part in relative.parts):
        raise ValueError("artifact escapes evidence")
    path = Path(root)
    if _is_link(path) or any(_is_link(parent) for parent in path.parents):
        raise ValueError("symlink evidence root")
    for part in relative.parts:
        path = path / part
        if _is_link(path):
            raise ValueError("symlink artifact component")
    if not path.resolve().is_relative_to(Path(root).resolve()) or not path.is_file():
        raise ValueError("missing/escaped artifact")
    if not re.fullmatch(r"[0-9a-f]{64}", digest) or sha256(path) != digest:
        raise ValueError("artifact hash mismatch")


def evaluate(policy_path, report, expected_source, verified_gates, evidence_root, *, mock=False):
    """Caller must first replay the existing mandatory owner verifiers.

    verified_gates is derived from those owner proofs, never from claim-report flags.
    No new physical/numerical analyzer or gate waiver is implemented here.
    """
    policy_path = Path(policy_path)
    policy = read_json(policy_path)
    if policy.get("schema_version") != 1 or set(policy.get("states", [])) != STATES:
        raise ValueError("unsupported claim policy")
    if policy.get("gate_contracts_unchanged") is not True:
        raise ValueError("claim policy cannot waive mandatory gates")
    _keys(report, {"schema_version", "policy_version", "policy_sha256", "source", "mode", "claims"})
    if (
        type(report["schema_version"]) is not int
        or report["schema_version"] != 1
        or report["policy_version"] != policy["policy_version"]
        or report["policy_sha256"] != sha256(policy_path)
    ):
        raise ValueError("wrong policy identity")
    _keys(expected_source, {"file_map_sha256", "git_digest", "frozen_commit"})
    for key, length in (("file_map_sha256", 64), ("git_digest", 64), ("frozen_commit", 40)):
        if not isinstance(expected_source[key], str) or not re.fullmatch(
            f"[0-9a-f]{{{length}}}", expected_source[key]
        ):
            raise ValueError("invalid trusted source identity")
    if report["source"] != expected_source or report["mode"] != ("MOCK" if mock else "REAL"):
        raise ValueError("source/mock mismatch")
    required, claims = _indexed(policy["claims"]), _indexed(report["claims"])
    if set(required) != set(claims):
        raise ValueError("missing/unknown claim inventory")
    for name, spec in required.items():
        row = claims[name]
        _keys(row, {"id", "state", "scope", "limitations", "evidence"})
        if (
            row["state"] not in spec["allowed_states"]
            or row["state"] not in STATES
            or row["scope"] != spec["scope"]
            or row["limitations"] != spec["limitations"]
        ):
            raise ValueError(f"unsupported/broadened claim: {name}")
        if not isinstance(row["evidence"], list):
            raise ValueError("invalid claim evidence")
        if row["state"] in {"IMPLEMENTED", "NOT_ESTABLISHED", "DEFERRED"}:
            if row["evidence"]:
                raise ValueError("non-validation state must not imply validation evidence")
            continue
        needs = {}
        for requirement in spec["evidence_requirements"]:
            gate = verified_gates.get(requirement["gate"])
            if not gate or gate.get("status") != requirement["status"]:
                raise ValueError("missing verified owner gate")
            cases = gate.get("case_bindings")
            if not isinstance(cases, dict) or not cases:
                raise ValueError("missing owner case bindings")
            selected = (
                cases
                if requirement["case"] == "*"
                else {requirement["case"]: cases.get(requirement["case"])}
            )
            for case, artifacts in selected.items():
                if not artifacts:
                    raise ValueError("missing required case")
                needs[(requirement["gate"], case)] = artifacts
        if not needs:
            raise ValueError("no validation entitlement for claim")
        required_identities = {
            (gate, case, artifact["path"], artifact["sha256"])
            for (gate, case), artifacts in needs.items()
            for artifact in artifacts
        }
        seen = set()
        for item in row["evidence"]:
            _keys(item, {"gate", "case", "path", "sha256"})
            pair = (item["gate"], item["case"])
            identity = (item["gate"], item["case"], item["path"], item["sha256"])
            if identity in seen or pair not in needs:
                raise ValueError("duplicate/unrelated claim evidence")
            seen.add(identity)
            if {"path": item["path"], "sha256": item["sha256"]} not in needs[pair]:
                raise ValueError("artifact not bound by verified owner")
            _artifact(evidence_root, item["path"], item["sha256"])
        if seen != required_identities:
            raise ValueError("incomplete claim evidence")
    return {
        "status": "MOCK_CLAIMS_VERIFIED" if mock else "CLAIM_ENTITLEMENTS_VERIFIED",
        "policy_version": policy["policy_version"],
        "policy_sha256": sha256(policy_path),
        "source": expected_source,
        "report_sha256": hashlib.sha256(
            json.dumps(report, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
        ).hexdigest(),
        "states": {key: row["state"] for key, row in claims.items()},
        "F08_scientific_status": policy["F08_scientific_status"],
        "F08_release_disposition": policy["F08_release_disposition"],
        "release_publication": False,
    }


def evaluate_release(
    planned,
    bundle,
    claim_report,
    policy_path,
    expected_policy_sha256,
    legacy_evaluate,
    *,
    mock=False,
):
    """Mandatory outer gate: unchanged legacy evaluation always runs first."""
    policy_path = Path(policy_path)
    expected_path = Path(planned["source"]) / "validation/config/scientific_claim_policy.json"
    if policy_path.resolve() != expected_path.resolve() or policy_path.is_symlink():
        raise ValueError("claim policy outside qualified source")
    if sha256(policy_path) != expected_policy_sha256:
        raise ValueError("claim policy differs from approved dispatcher binding")
    result = legacy_evaluate(planned, bundle, mock=mock)
    allowed = "MOCK_PASS" if mock else "ICARION_V1_2_APPROVED_POLICY_PASS"
    if result.get("status") != allowed:
        return result  # Claims never turn missing/failed mandatory evidence into PASS.
    proof = bundle.get("owner_verification_receipt")
    if not isinstance(proof, dict):
        raise ValueError("missing verified owner proof for claims")
    if mock:
        source = proof.get("mock_source")
    else:
        manifest = read_json(proof["execution_manifest"]["path"])
        # The unchanged real legacy evaluator has already verified this manifest.
        source = {
            "file_map_sha256": planned["source_file_map_sha256"],
            "git_digest": manifest["git_source_identity"]["digest"],
            "frozen_commit": manifest["frozen_commit"],
        }
    root = Path(planned["run"])
    gates = {}
    for gate in proof.get("gates", []):
        if gate["id"] in gates:
            raise ValueError("duplicate verified owner gate")
        cases = {}
        for case, files in gate["case_bindings"].items():
            converted = []
            for artifact in files:
                path = Path(artifact["path"])
                if not path.is_absolute() or not path.is_relative_to(root):
                    raise ValueError("unbound owner artifact path")
                converted.append(
                    {"path": str(path.relative_to(root)), "sha256": artifact["sha256"]}
                )
            cases[case] = converted
        gates[gate["id"]] = {"status": gate["status"], "case_bindings": cases}
    claim_result = evaluate(policy_path, claim_report, source, gates, root, mock=mock)
    return {
        **result,
        "scientific_claim_entitlements": claim_result,
        "F08_scientific_status": "CONDITIONAL_OPEN",
        "F08_release_disposition": "DEFERRED_QUANTITATIVE_VALIDATION_OBLIGATION",
    }
