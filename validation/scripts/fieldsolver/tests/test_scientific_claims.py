# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Adversarial synthetic owner proofs only; never run physical workloads."""

import copy
import os
import subprocess
import stat
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[4]
SPEC = importlib.util.spec_from_file_location(
    "scientific_claims", ROOT / "validation/scripts/physics/scientific_claims.py"
)
claims = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(claims)
POLICY = ROOT / "validation/config/scientific_claim_policy.json"


@pytest.fixture
def context(tmp_path):
    policy = claims.read_json(POLICY)
    source = {"file_map_sha256": "a" * 64, "git_digest": "b" * 64, "frozen_commit": "c" * 40}
    artifact = tmp_path / "owner.json"
    artifact.write_text('{"synthetic": true}')
    reference = {"path": artifact.name, "sha256": claims.sha256(artifact)}
    gates = {}
    report = {
        "schema_version": 1,
        "policy_version": policy["policy_version"],
        "policy_sha256": claims.sha256(POLICY),
        "source": source,
        "mode": "REAL",
        "claims": [],
    }
    for spec in policy["claims"]:
        state = next(
            (
                s
                for s in spec["allowed_states"]
                if s in {"NUMERICALLY_VERIFIED", "PHYSICALLY_VALIDATED"}
            ),
            spec["allowed_states"][0],
        )
        row = {
            "id": spec["id"],
            "state": state,
            "scope": spec["scope"],
            "limitations": spec["limitations"],
            "evidence": [],
        }
        for need in spec["evidence_requirements"]:
            case = "owned-case" if need["case"] == "*" else need["case"]
            gate = gates.setdefault(need["gate"], {"status": need["status"], "case_bindings": {}})
            gate["case_bindings"][case] = [reference]
            row["evidence"].append({"gate": need["gate"], "case": case, **reference})
        report["claims"].append(row)
    return report, source, gates, tmp_path


def run(context):
    report, source, gates, root = context
    return claims.evaluate(POLICY, report, source, gates, root)


def row(context, name):
    return next(r for r in context[0]["claims"] if r["id"] == name)


def test_synthetic_complete_entitlements(context):
    out = run(context)
    assert out["status"] == "CLAIM_ENTITLEMENTS_VERIFIED"
    assert out["F08_scientific_status"] == "CONDITIONAL_OPEN"
    assert out["states"]["direct_quantitative_transport"] == "DEFERRED"
    assert out["release_publication"] is False


@pytest.mark.parametrize(
    "mutation",
    [
        "missing",
        "duplicate",
        "unknown",
        "wrong_source",
        "wrong_policy",
        "mock",
        "extra_field",
        "no_gate",
        "failed_gate",
        "missing_case",
        "missing_evidence",
        "unowned",
        "duplicate_evidence",
        "hash",
        "path_escape",
        "absolute",
        "limit_removed",
        "broaden_scope",
    ],
)
def test_adversarial_reports_reject(context, mutation):
    report, _, gates, root = context
    target = row(context, "hss_algorithm")
    if mutation == "missing":
        report["claims"].pop()
    elif mutation == "duplicate":
        report["claims"].append(copy.deepcopy(target))
    elif mutation == "unknown":
        target["id"] = "unrestricted-physical-validity"
    elif mutation == "wrong_source":
        report["source"] = {**report["source"], "frozen_commit": "d" * 40}
    elif mutation == "wrong_policy":
        report["policy_sha256"] = "0" * 64
    elif mutation == "mock":
        report["mode"] = "MOCK"
    elif mutation == "extra_field":
        target["physical_pass"] = True
    elif mutation == "no_gate":
        gates.pop("CORE")
    elif mutation == "failed_gate":
        gates["CORE"]["status"] = "FAIL"
    elif mutation == "missing_case":
        gates["CORE"]["case_bindings"].clear()
    elif mutation == "missing_evidence":
        target["evidence"].clear()
    elif mutation == "unowned":
        target["evidence"][0]["path"] = "unowned.json"
    elif mutation == "duplicate_evidence":
        target["evidence"].append(copy.deepcopy(target["evidence"][0]))
    elif mutation == "hash":
        (root / "owner.json").write_text("changed")
    elif mutation in {"path_escape", "absolute"}:
        name = "../owner.json" if mutation == "path_escape" else str(root / "owner.json")
        target["evidence"][0]["path"] = name
        gates["FIELDSOLVER"]["case_bindings"]["cpp"][0] = {
            **gates["FIELDSOLVER"]["case_bindings"]["cpp"][0],
            "path": name,
        }
    elif mutation == "limit_removed":
        target["limitations"] = []
    elif mutation == "broaden_scope":
        target["scope"] = "all-HSS-all-timesteps"
    with pytest.raises(ValueError):
        run(context)


@pytest.mark.parametrize(
    "name",
    [
        "direct_quantitative_transport",
        "investigated_hss_transport",
        "twims_quantitative_transport",
        "largeN_SC_diagnostics",
        "legacy_drift_observable",
    ],
)
def test_owner_deferred_or_unestablished_claim_cannot_be_promoted(context, name):
    row(context, name)["state"] = "PHYSICALLY_VALIDATED"
    with pytest.raises(ValueError):
        run(context)


def test_parent_symlink_rejected(context):
    report, _, gates, root = context
    outside = root / "outside"
    outside.mkdir()
    (outside / "owner.json").write_text("{}")
    link = root / "link"
    if os.name == "nt":
        subprocess.run(["cmd", "/c", "mklink", "/J", str(link), str(outside)],
                       check=True, capture_output=True)
        assert link.lstat().st_file_attributes & stat.FILE_ATTRIBUTE_REPARSE_POINT
        assert link.resolve() == outside.resolve()
    else:
        link.symlink_to(outside, target_is_directory=True)
    identity = {"path": "link/owner.json", "sha256": claims.sha256(outside / "owner.json")}
    target = row(context, "hss_algorithm")
    target["evidence"][0].update(identity)
    gates["FIELDSOLVER"]["case_bindings"]["cpp"] = [identity]
    with pytest.raises(ValueError):
        run(context)


@pytest.mark.parametrize("text", ['{"a":1,"a":2}', '{"a":NaN}', '{"a":Infinity}'])
def test_strict_json(tmp_path, text):
    path = tmp_path / "bad.json"
    path.write_text(text)
    with pytest.raises(ValueError):
        claims.read_json(path)


def test_release_outer_gate_never_bypasses_mandatory_failures(context, tmp_path):
    calls = []
    source_root = tmp_path / "source"
    policy = source_root / "validation/config/scientific_claim_policy.json"
    policy.parent.mkdir(parents=True)
    policy.write_bytes(POLICY.read_bytes())

    def legacy(plan, bundle, **kwargs):
        calls.append(True)
        return {"status": "INCOMPLETE"}

    out = claims.evaluate_release(
        {"source": str(source_root)}, {}, None, policy, claims.sha256(policy), legacy
    )
    assert out == {"status": "INCOMPLETE"} and calls == [True]


def test_successful_legacy_without_claim_proof_rejects(context, tmp_path):
    policy = tmp_path / "validation/config/scientific_claim_policy.json"
    policy.parent.mkdir(parents=True)
    policy.write_bytes(POLICY.read_bytes())

    def legacy(*args, **kwargs):
        return {"status": "ICARION_V1_2_APPROVED_POLICY_PASS"}

    with pytest.raises(ValueError):
        claims.evaluate_release(
            {"source": str(tmp_path)}, {}, context[0], policy, claims.sha256(policy), legacy
        )


def test_complete_real_wrapper_and_missing_report(context):
    report, source, gates, root = context
    policy = root / "validation/config/scientific_claim_policy.json"
    policy.parent.mkdir(parents=True)
    policy.write_bytes(POLICY.read_bytes())
    manifest = root / "execution.json"
    import json

    manifest.write_text(
        json.dumps(
            {
                "frozen_commit": source["frozen_commit"],
                "git_source_identity": {"digest": source["git_digest"]},
            }
        )
    )
    proof = {"execution_manifest": {"path": str(manifest)}, "gates": []}
    for name, gate in gates.items():
        bindings = {
            case: [{"path": str(root / f["path"]), "sha256": f["sha256"]} for f in files]
            for case, files in gate["case_bindings"].items()
        }
        proof["gates"].append({"id": name, "status": gate["status"], "case_bindings": bindings})
    called = []

    def legacy(*args, **kwargs):
        called.append(True)
        return {"status": "ICARION_V1_2_APPROVED_POLICY_PASS"}

    plan = {
        "source": str(root),
        "run": str(root),
        "source_file_map_sha256": source["file_map_sha256"],
    }
    bundle = {"owner_verification_receipt": proof}
    out = claims.evaluate_release(plan, bundle, report, policy, claims.sha256(policy), legacy)
    assert out["scientific_claim_entitlements"]["F08_scientific_status"] == "CONDITIONAL_OPEN"
    assert called == [True]
    with pytest.raises(ValueError):
        claims.evaluate_release(plan, bundle, None, policy, claims.sha256(policy), legacy)


def test_policy_substitution_rejects_before_legacy(context):
    with pytest.raises(ValueError):
        claims.evaluate_release(
            {"source": str(ROOT)},
            {},
            context[0],
            POLICY,
            "0" * 64,
            lambda *a, **k: pytest.fail("unqualified policy reached legacy"),
        )


@pytest.mark.parametrize("case", ["omitted", "complete", "unrelated", "changed", "no_owner", "deferred", "hss_promotion"])
def test_complete_owner_artifact_set(context, case):
    report, _, gates, root = context
    target = row(context, "hss_algorithm")
    artifact = root / "second-owner.json"
    artifact.write_text('{"second_required_artifact": true}')
    reference = {"path": artifact.name, "sha256": claims.sha256(artifact)}
    gates["FIELDSOLVER"]["case_bindings"]["cpp"].append(reference)
    # Both claims consume the same mandatory case; both must bind its full set.
    for name in ["hss_algorithm", "direct_fixed_kernel"]:
        row(context, name)["evidence"].append({"gate": "FIELDSOLVER", "case": "cpp", **reference})
    if case == "omitted":
        target["evidence"].pop()
    elif case == "unrelated":
        target["evidence"][-1]["gate"] = "UNRELATED_OWNER"
    elif case == "changed":
        artifact.write_text('{"changed_after_owner_verification": true}')
    elif case == "no_owner":
        del gates["FIELDSOLVER"]
    elif case == "hss_promotion":
        row(context, "investigated_hss_transport")["state"] = "PHYSICALLY_VALIDATED"
    if case in {"complete", "deferred"}:
        result = run(context)
        assert result["states"]["direct_quantitative_transport"] == "DEFERRED"
        assert result["F08_scientific_status"] == "CONDITIONAL_OPEN"
    else:
        with pytest.raises(ValueError):
            run(context)
