#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Read-only identity preflight. Does not import trajectories or execute physics."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np
from artifact_contract import local_payloads, strict_json, string, validate_artifact
from test_suite_evidence import sha256

METHODS = {"stored_field", "trilinear_phi_gradient", "ring_rz", "native_fem"}
UNITS = {"coordinates": "m", "field": "V/m", "potential": "V"}


def scalar(handle, path):
    # No external or soft-link metadata dependencies in an immutable receipt.
    parts = path.strip("/").split("/")
    for i in range(1, len(parts) + 1):
        if not isinstance(handle.get("/".join(parts[:i]), getlink=True), h5py.HardLink):
            raise ValueError(f"Nonlocal/missing metadata: {path}")
    dataset = handle[path]
    if dataset.shape != ():
        raise ValueError(f"Expected scalar metadata: {path}")
    return dataset[()]


def valid_digest(value):
    return (isinstance(value, str) and len(value) == 64
            and all(c in "0123456789abcdef" for c in value))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def bindings(config, files, config_filename):
    """Associate inventory order with config terms, not a second config loader."""
    result = []
    for domain_index, domain in enumerate(config["domains"]):
        fields = domain.get("fields", {})
        require(not fields.get("legacy_field_array_file"), "Unqualified legacy field binding")
        for term_index, term in enumerate(fields.get("field_array_terms", [])):
            method = term.get("field_evaluation_method", "stored_field")
            require(method in METHODS, "Unknown provider identity")
            filename = term["file"]
            require(isinstance(filename, str) and bool(filename), "Invalid config field reference")
            require(len(result) < len(files), "Config has unrecorded required field")
            recorded = files[len(result)]
            if filename != recorded:
                require(config.get("path_base") == "config" and config_filename.is_absolute(),
                        "Cannot prove config-to-field path binding")
                require(str((config_filename.parent / filename).resolve()) == recorded,
                        "Config field differs from recorded inventory")
            result.append({"domain": domain_index, "term": term_index, "method": method})
    require(len(result) == len(files), "Unbound field inventory entries")
    return result


def verify(trajectory, mapping_path, validator, receipt=None):
    trajectory = Path(trajectory).resolve(strict=True)
    mapping_path = Path(mapping_path).resolve(strict=True)
    receipt = {} if receipt is None else receipt
    trajectory_hash, mapping_hash = sha256(trajectory), sha256(mapping_path)
    validator = Path(validator).resolve(strict=True)
    validator_hash = sha256(validator)
    receipt.update(schema_version=1, status="CHECKING", reader_sha256=validator_hash,
                   trajectory_sha256=trajectory_hash,
                   mapping_sha256=mapping_hash, checked=[],
                   meaning="Artifact identity/reader preflight only; no resimulation or release acceptance")
    mapping = strict_json(mapping_path.read_text())
    require(type(mapping.get("schema_version")) is int and mapping["schema_version"] == 1, "Unsupported relocation manifest")
    require(not any(mapping.get(key, False) for key in (
        "allow_directory_search", "allow_missing_required", "automatic_replay_import")),
        "Unsafe relocation policy")
    require(mapping.get("trajectory_h5", {}).get("sha256") == trajectory_hash,
            "Trajectory identity mismatch")
    declared = Path(mapping["trajectory_h5"]["path"])
    if not declared.is_absolute():
        declared = mapping_path.parent / declared
    require(declared.resolve(strict=True) == trajectory, "Trajectory path binding mismatch")
    with h5py.File(trajectory, "r") as handle:
        local_payloads(handle)
        config_raw = scalar(handle, "metadata/config/config_json")
        config_raw = config_raw if isinstance(config_raw, bytes) else string(config_raw).encode()
        require(len(config_raw) <= 16 * 1024 * 1024, "Config snapshot too large")
        require(hashlib.sha256(config_raw).hexdigest() == mapping.get("resolved_config_sha256"),
                "Resolved configuration identity mismatch")
        config = strict_json(config_raw)
        require(string(scalar(handle, "metadata/config/format_version")) == "2.0.0",
                "Unqualified trajectory configuration format")
        embed = scalar(handle, "metadata/config/embed_field_arrays")
        require(isinstance(embed, (bool, int, np.integer, np.bool_)) and int(embed) in (0, 1),
                "Malformed embedding policy")
        require(bool(embed) == config.get("output", {}).get("embed_field_arrays", False),
                "Configuration embedding policy mismatch")
        base = "metadata/reproducibility/"
        receipt["recorded_build"] = {
            key: string(scalar(handle, base + key)) for key in ("git_hash", "code_version")}
        receipt["resolved_config_sha256"] = hashlib.sha256(config_raw).hexdigest()
        config_filename = Path(string(scalar(handle, base + "input_blobs/config_json_filename")))
        inventory = handle[base + "input_hash/field_arrays"]
        files = inventory["files"].asstr()[...].reshape(-1).tolist()
        digests = inventory["sha256"].asstr()[...].reshape(-1).tolist()
        require(bool(files) and len(files) == len(digests), "Malformed or empty required inventory")
        expected_bindings = bindings(config, files, config_filename)
        entries = mapping.get("mapping")
        require(isinstance(entries, list) and len(entries) == len(files), "Incomplete mapping")
        indexed = {}
        for entry in entries:
            key = entry["inventory_entry"]
            require(key not in indexed, "Duplicate relocation identity")
            indexed[key] = entry
        require(set(indexed) == {f"field_{i}" for i in range(len(files))},
                "Unknown or missing relocation identity")
        blobs = handle[base + "input_blobs/field_arrays"]
        allowed = {f"blob_{i}{suffix}" for i in range(len(files))
                   for suffix in ("", "_status", "_filename")}
        require(set(blobs) <= allowed, "Unknown field payload")
        geometry = None
        for i, (filename, digest) in enumerate(zip(files, digests)):
            require(valid_digest(digest), "Malformed or unverifiable required SHA256")
            entry = indexed[f"field_{i}"]
            detail_path = base + f"input_hash/field_arrays/details/field_{i}/"
            require(string(scalar(handle, detail_path + "filename")) == filename,
                    "Contradictory recorded filename")
            require(string(scalar(handle, detail_path + "sha256")) == digest,
                    "Contradictory recorded digest")
            size = scalar(handle, detail_path + "size_bytes")
            require(isinstance(size, (int, np.integer)) and not isinstance(size, (bool, np.bool_))
                    and int(size) > 0, "Invalid recorded byte size")
            size = int(size)
            require(entry.get("required") is True and entry.get("recorded_filename") == filename
                    and entry.get("expected_sha256") == digest
                    and type(entry.get("expected_size_bytes")) is int
                    and entry["expected_size_bytes"] == size, "Unbound mapping identity")
            require(entry.get("provider_bindings") == [expected_bindings[i]],
                    "Provider identity mismatch")
            require(entry.get("expected_units") == UNITS, "Unqualified mapping units")
            for key, expected in (("units_coordinates", "m"), ("units_field", "V/m"),
                                  ("units_potential", "V")):
                require(string(scalar(handle, detail_path + key)) == expected,
                        "Recorded units mismatch")
            target = Path(entry["relocated_path"])
            if not target.is_absolute():
                target = mapping_path.parent / target
            target = target.resolve(strict=True)
            require(target.is_file() and target.stat().st_size == size, "Required field byte size mismatch")
            require(sha256(target) == digest, "Required field SHA256 mismatch")
            method = expected_bindings[i]["method"]
            checked = validate_artifact(target, method, validator)
            require(checked["sha256"] == digest, "Field changed during preflight")
            require(checked["reader_sha256"] == validator_hash, "Reader identity changed")
            if method in {"ring_rz", "native_fem"}:
                contract = checked["geometry_identity"]
                require(bool(contract) and (geometry is None or geometry == contract),
                        "Incompatible phase geometry identities")
                geometry = contract
            blob = f"blob_{i}"
            require(string(scalar(handle, base + f"input_blobs/field_arrays/{blob}_filename"))
                    == filename, "Payload filename mismatch")
            status = string(scalar(handle, base + f"input_blobs/field_arrays/{blob}_status"))
            if not embed:
                require(status == "disabled_by_config" and blob not in blobs,
                        "Default false contradicts field payload/status")
            elif status == "embedded":
                require(blob in blobs and isinstance(blobs.get(blob, getlink=True), h5py.HardLink),
                        "Missing or nonlocal embedded field")
                data = blobs[blob]
                require(data.ndim == 1 and data.dtype == np.dtype("uint8") and data.size == size,
                        "Malformed embedded field bytes")
                actual = hashlib.sha256()
                for start in range(0, data.size, 1024 * 1024):
                    actual.update(data[start:start + 1024 * 1024].tobytes())
                require(actual.hexdigest() == digest, "Embedded field SHA256 mismatch")
            else:
                require(status == "skipped_size_limit" and blob not in blobs,
                        "Invalid embedding status")
                cap = scalar(handle, base + "embed_max_bytes")
                require(isinstance(cap, (int, np.integer)) and 0 <= int(cap) < size,
                        "Unproved embedding size limit")
            checked["inventory_entry"] = f"field_{i}"
            checked["provider_binding"] = expected_bindings[i]
            checked["payload_status"] = status
            receipt["checked"].append(checked)
    require(sha256(trajectory) == trajectory_hash and sha256(mapping_path) == mapping_hash,
            "Receipt inputs changed during preflight")
    require(sha256(validator) == validator_hash, "Reader changed before receipt")
    for checked in receipt["checked"]:
        require(sha256(Path(checked["path"])) == checked["sha256"], "Field changed before receipt")
    receipt.update(status="PASS", checked_at=datetime.now(timezone.utc).isoformat(),
                   checker_sha256=sha256(Path(__file__)),
                   artifact_contract_sha256=sha256(Path(__file__).with_name("artifact_contract.py")))
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trajectory", required=True, type=Path)
    parser.add_argument("--mapping", required=True, type=Path)
    parser.add_argument("--artifact-validator", required=True, type=Path)
    parser.add_argument("--receipt", required=True, type=Path)
    args = parser.parse_args()
    # Reserve even nonexistent inputs so FAIL reporting cannot create them.
    if args.receipt.resolve() in {args.trajectory.resolve(), args.mapping.resolve(),
                                  args.artifact_validator.resolve()}:
        parser.error("Receipt collides with an input path")
    # Refuse overwrite, including aliases to originals or historical evidence.
    if args.receipt.exists():
        parser.error("Receipt already exists")
    # Even a missing required artifact is a reserved input path. Never create
    # a failure receipt there merely because Path.exists() returned false.
    try:
        relocation = strict_json(args.mapping.read_text())
        for entry in relocation.get("mapping", []):
            target = Path(entry["relocated_path"])
            if not target.is_absolute():
                target = args.mapping.resolve().parent / target
            if target.resolve() == args.receipt.resolve():
                parser.error("Receipt collides with a required artifact path")
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        # Malformed mapping still produces a FAIL receipt at a fresh path;
        # valid mappings can never write onto a declared artifact.
        pass
    receipt = {"trajectory": str(args.trajectory), "mapping": str(args.mapping),
               "artifact_validator": str(args.artifact_validator)}
    try:
        verify(args.trajectory, args.mapping, args.artifact_validator, receipt)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError, AttributeError,
            IndexError, OverflowError, subprocess.SubprocessError) as error:
        receipt.update(status="FAIL", error=str(error),
                       checked_at=datetime.now(timezone.utc).isoformat(),
                       checker_sha256=sha256(Path(__file__)),
                   artifact_contract_sha256=sha256(Path(__file__).with_name("artifact_contract.py")))
    with args.receipt.open("x", encoding="utf-8") as stream:
        json.dump(receipt, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(receipt["status"])
    return 0 if receipt["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
