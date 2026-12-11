# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Read-only artifact metadata checks; C++ providers own physical interpretation."""
from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

import h5py
import numpy as np
from test_suite_evidence import sha256


def strict_json(text):
    def unique(pairs):
        value = {}
        for key, item in pairs:
            if key in value:
                raise ValueError(f"Duplicate JSON key: {key}")
            value[key] = item
        return value
    def nonfinite(value):
        raise ValueError(f"Nonfinite JSON: {value}")
    return json.loads(text, object_pairs_hook=unique, parse_constant=nonfinite)


def string(value):
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if not isinstance(value, str):
        raise ValueError("Expected a string")
    return value


def authority_check(path, method, executable):
    executable = Path(executable).resolve(strict=True)
    tool_hash = sha256(executable)
    before = sha256(Path(path))
    result = subprocess.run([str(executable), method, str(Path(path).resolve(strict=True))],
                            capture_output=True, text=True, timeout=60, check=False)
    if result.returncode:
        raise ValueError(f"Authoritative reader rejected artifact: {result.stderr.strip()}")
    answer = strict_json(result.stdout)
    if (answer.get("status") != "PASS" or answer.get("method") != method
            or answer.get("sha256") != before or sha256(Path(path)) != before
            or sha256(executable) != tool_hash):
        raise ValueError("Reader receipt or input identity changed")
    if not isinstance(answer.get("geometry_identity"), str):
        raise ValueError("Reader omitted geometry identity")
    answer["reader_executable"] = str(executable)
    answer["reader_sha256"] = tool_hash
    return answer


def local_payloads(handle):
    visited = set()

    def walk(group):
        address = h5py.h5o.get_info(group.id).addr
        if address in visited:
            return
        visited.add(address)
        for name in group:
            if not isinstance(group.get(name, getlink=True), h5py.HardLink):
                raise ValueError("Nonlocal or soft-linked HDF5 input")
            item = group[name]
            if isinstance(item, h5py.Group):
                walk(item)
            elif item.is_virtual or item.external:
                raise ValueError("Externally backed HDF5 input")
    walk(handle)


def validate_artifact(path, method, executable):
    path = Path(path).resolve(strict=True)
    with h5py.File(path, "r") as handle:
        local_payloads(handle)
    result = authority_check(path, method, executable)
    with h5py.File(path, "r") as handle:
        for name, expected in (("units_coordinates", "m"), ("units_field", "V/m"),
                               ("units_potential", "V")):
            if string(handle.attrs[name]) != expected:
                raise ValueError(f"Artifact units mismatch: {name}")
        if method == "ring_rz":
            if (string(handle.attrs["icarion_artifact_type"]) != "rotational_symmetric_field"
                    or string(handle.attrs["rotational_field_format_version"]) != "1.0.0"):
                raise ValueError("Unsupported native RZ format")
            for name, unit in (("r", "m"), ("z", "m"), ("Er", "V/m"),
                               ("Ez", "V/m"), ("phi", "V"), ("solver_phi", "V")):
                if string(handle[name].attrs["units"]) != unit:
                    raise ValueError(f"Native RZ dataset units mismatch: {name}")
            shape = (handle["r"].size, handle["z"].size)
            for name in ("r", "z"):
                axis = np.asarray(handle[name])
                if (axis.ndim != 1 or axis.dtype.kind != "f" or axis.size < 2
                        or not np.isfinite(axis).all() or not (np.diff(axis) > 0).all()):
                    raise ValueError("Invalid RZ axis")
            mask = np.asarray(handle["valid_mask"])
            if (mask.shape != shape or mask.dtype != np.dtype("uint8")
                    or not np.isin(mask, [0, 1]).all() or not np.any(mask == 1)):
                raise ValueError("Malformed or empty native RZ mask")
            valid = mask == 1
            for name in ("Er", "Ez", "phi"):
                values = np.asarray(handle[name])
                if (values.shape != shape or values.dtype.kind != "f"
                        or not np.isfinite(values[valid]).all()
                        or not np.isnan(values[~valid]).all()):
                    raise ValueError(f"Native RZ validity-mask contract: {name}")
            potential = np.asarray(handle["solver_phi"])
            if (potential.shape != shape or potential.dtype.kind != "f"
                    or not np.isfinite(potential).all()
                    or not np.array_equal(potential[valid], handle["phi"][:][valid])):
                raise ValueError("Native RZ solver potential contract")
            result["format"] = "rotational_symmetric_rz/1.0.0"
        elif method == "native_fem":
            if (string(handle.attrs["native_fem_format"]) != "icarion-native-tetrahedral-field"
                    or string(handle.attrs["native_fem_format_version"]) != "1.0.0"):
                raise ValueError("Unsupported native FEM format")
            result["format"] = "native_tetrahedral/1.0.0"
        else:
            if (string(handle.attrs["icarion_artifact_type"]) != "field_array"
                    or string(handle.attrs["field_array_format_version"]) != "1.0.0"):
                raise ValueError("Unsupported Cartesian artifact format")
            result["format"] = "cartesian_field_array/1.0.0"
    if sha256(path) != result["sha256"]:
        raise ValueError("Artifact changed during metadata validation")
    result["path"] = str(path)
    result["size_bytes"] = path.stat().st_size
    result["units"] = {"coordinates": "m", "field": "V/m", "potential": "V"}
    result["geometry_sha256"] = hashlib.sha256(result["geometry_identity"].encode()).hexdigest()
    return result
