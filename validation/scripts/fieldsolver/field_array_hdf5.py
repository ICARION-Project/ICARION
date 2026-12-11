# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""FieldArray HDF5 loading helpers for validation scripts."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
from field_array_contract import FIELD_ARRAY_V1_DATASET_ATTRS, FIELD_ARRAY_V1_REQUIRED_ATTRS


@dataclass(frozen=True)
class StrictFieldArrayV1:
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    ex: np.ndarray
    ey: np.ndarray
    ez: np.ndarray
    phi: np.ndarray
    valid_mask: np.ndarray
    metadata: dict[str, str]


def legacy_internal_to_xyz(values: np.ndarray, shape: tuple[int, int, int]) -> np.ndarray:
    return values.ravel(order="C").reshape(shape, order="F")


def _attr_text(value: object) -> str | None:
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if value is None:
        return None
    return str(value)


def _validate_axis(path: Path, name: str, values: np.ndarray) -> None:
    if values.ndim != 1:
        raise ValueError(f"{path}:{name} must be one-dimensional")
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{path}:{name} contains non-finite values")
    if values.size < 2 or not np.all(np.diff(values) > 0.0):
        raise ValueError(f"{path}:{name} must be strictly increasing")


def load_field_array_v1_strict(path: Path, *, require_phi: bool = False) -> StrictFieldArrayV1:
    with h5py.File(path, "r") as handle:
        metadata: dict[str, str] = {}
        for key, expected in FIELD_ARRAY_V1_REQUIRED_ATTRS.items():
            actual = _attr_text(handle.attrs.get(key))
            if actual != expected:
                raise ValueError(f"{path}: expected {key}={expected!r}, got {actual!r}")
            metadata[key] = actual

        required_datasets = ("x", "y", "z", "Ex", "Ey", "Ez", "phi") if require_phi else ("x", "y", "z", "Ex", "Ey", "Ez")
        for dataset in required_datasets:
            attrs = FIELD_ARRAY_V1_DATASET_ATTRS[dataset]
            if dataset not in handle:
                raise ValueError(f"{path}: missing dataset {dataset}")
            for key, expected in attrs.items():
                actual = _attr_text(handle[dataset].attrs.get(key))
                if actual != expected:
                    raise ValueError(f"{path}:{dataset} expected {key}={expected!r}, got {actual!r}")

        x = np.asarray(handle["x"], dtype=float)
        y = np.asarray(handle["y"], dtype=float)
        z = np.asarray(handle["z"], dtype=float)
        for label, values in (("x", x), ("y", y), ("z", z)):
            _validate_axis(path, label, values)

        expected_shape = (x.size, y.size, z.size)
        if "valid_mask" not in handle:
            raise ValueError(f"{path}: missing dataset valid_mask")
        valid_mask = np.asarray(handle["valid_mask"], dtype=np.uint8)
        if valid_mask.shape != expected_shape:
            raise ValueError(f"{path}: valid_mask shape {valid_mask.shape}, expected {expected_shape}")
        if not np.all((valid_mask == 0) | (valid_mask == 1)):
            raise ValueError(f"{path}: valid_mask contains values other than 0 or 1")

        fields: dict[str, np.ndarray] = {}
        for name in ("Ex", "Ey", "Ez"):
            values = np.asarray(handle[name], dtype=float)
            if values.shape != expected_shape:
                raise ValueError(f"{path}:{name} has unexpected shape {values.shape}, expected {expected_shape}")
            if np.any((valid_mask == 1) & ~np.isfinite(values)):
                raise ValueError(f"{path}:{name} contains non-finite values at valid nodes")
            if np.any((valid_mask == 0) & ~np.isnan(values)):
                raise ValueError(f"{path}:{name} contains finite values at invalid nodes")
            fields[name] = values
        if require_phi:
            values = np.asarray(handle["phi"], dtype=float)
            if values.shape != expected_shape:
                raise ValueError(f"{path}:phi has unexpected shape {values.shape}, expected {expected_shape}")
            if np.any((valid_mask == 1) & ~np.isfinite(values)):
                raise ValueError(f"{path}:phi contains non-finite values at valid nodes")
            if np.any((valid_mask == 0) & ~np.isnan(values)):
                raise ValueError(f"{path}:phi contains finite values at invalid nodes")
            fields["phi"] = values

    return StrictFieldArrayV1(
        x=x,
        y=y,
        z=z,
        ex=fields["Ex"],
        ey=fields["Ey"],
        ez=fields["Ez"],
        phi=fields.get("phi", np.full((x.size, y.size, z.size), np.nan, dtype=float)),
        valid_mask=valid_mask,
        metadata=metadata,
    )


def load_field_array_hdf5(
    path: Path,
    require_all_valid: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    with h5py.File(path, "r") as handle:
        version = handle.attrs.get("field_array_format_version")
        if isinstance(version, bytes):
            version = version.decode("utf-8")
        if version not in (None, "1.0.0"):
            raise ValueError(f"{path}: unsupported field_array_format_version {version!r}")
        x = np.array(handle["x"], dtype=float)
        y = np.array(handle["y"], dtype=float)
        z = np.array(handle["z"], dtype=float)
        for label, values in (("x", x), ("y", y), ("z", z)):
            if not np.all(np.isfinite(values)):
                raise ValueError(f"{path}:{label} contains non-finite values")
            if values.size < 2 or not np.all(np.diff(values) > 0.0):
                raise ValueError(f"{path}:{label} must be strictly increasing")
        expected_shape = (x.size, y.size, z.size)
        valid_mask = None
        strict_v1 = load_field_array_v1_strict(path, require_phi=True) if version == "1.0.0" else None
        if strict_v1 is not None:
            valid_mask = strict_v1.valid_mask

        def field(name: str) -> np.ndarray:
            values = np.array(getattr(strict_v1, name.lower()) if strict_v1 is not None else handle[name], dtype=float)
            if values.size != x.size * y.size * z.size:
                raise ValueError(f"{path}:{name} has unexpected size {values.size}, expected {x.size * y.size * z.size}")
            if version == "1.0.0":
                if values.shape != expected_shape:
                    raise ValueError(f"{path}:{name} has unexpected shape {values.shape}, expected {expected_shape}")
                assert valid_mask is not None
                if np.any((valid_mask == 1) & ~np.isfinite(values)):
                    raise ValueError(f"{path}:{name} contains non-finite values at valid nodes")
                if np.any((valid_mask == 0) & ~np.isnan(values)):
                    raise ValueError(f"{path}:{name} contains finite values at invalid nodes")
                if require_all_valid and np.any(valid_mask == 0):
                    raise ValueError(f"{path}:{name} has invalid masked nodes in a gated analytic validation region")
                values = np.where(valid_mask == 1, values, 0.0)
            else:
                if not np.all(np.isfinite(values)):
                    raise ValueError(f"{path}:{name} contains non-finite values")
                values = legacy_internal_to_xyz(values, expected_shape)
            if values.shape == expected_shape:
                return values
            raise ValueError(f"{path}:{name} has unexpected shape {values.shape}, expected {expected_shape}")

        ex = field("Ex")
        ey = field("Ey")
        ez = field("Ez")
        phi = field("phi")
    return x, y, z, ex, ey, ez, phi
