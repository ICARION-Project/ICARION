#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Inspect or convert ICARION FieldArray HDF5 artifacts to v1.0.0."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation" / "scripts" / "fieldsolver"))

from field_array_contract import FIELD_ARRAY_V1_DATASET_ATTRS, FIELD_ARRAY_V1_REQUIRED_ATTRS  # noqa: E402


def _attr(handle: h5py.File, name: str) -> str | None:
    value = handle.attrs.get(name)
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return value


def _check_axis(values: np.ndarray, name: str) -> None:
    if values.ndim != 1 or values.size < 2:
        raise ValueError(f"{name}: axis must be 1D with at least two nodes")
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{name}: axis contains non-finite values")
    if not np.all(np.diff(values) > 0.0):
        raise ValueError(f"{name}: axis must be strictly increasing")


def inspect(path: Path) -> str:
    with h5py.File(path, "r") as handle:
        version = _attr(handle, "field_array_format_version")
        mode = "legacy-unversioned" if version is None else f"v{version}"
        x = np.array(handle["x"], dtype=float)
        y = np.array(handle["y"], dtype=float)
        z = np.array(handle["z"], dtype=float)
        for name, values in (("x", x), ("y", y), ("z", z)):
            _check_axis(values, name)
        shape = (x.size, y.size, z.size)
        if version is None:
            for name in ("Ex", "Ey", "Ez", "phi"):
                if name not in handle:
                    if name == "phi":
                        continue
                    raise ValueError(f"{path}: missing dataset {name}")
                values = np.array(handle[name], dtype=float)
                if np.array(handle[name]).size != x.size * y.size * z.size:
                    raise ValueError(f"{name}: legacy dataset size does not match axes")
                if not np.all(np.isfinite(values)):
                    raise ValueError(f"{name}: legacy dataset contains non-finite values")
            return f"{path}: {mode}, shape={shape}, SI units assumed, all nodes valid"
        if version != "1.0.0":
            raise ValueError(f"{path}: unsupported explicit field_array_format_version={version!r}")
        for name, expected in FIELD_ARRAY_V1_REQUIRED_ATTRS.items():
            actual = _attr(handle, name)
            if actual != expected:
                raise ValueError(f"{path}: attribute {name}={actual!r}, expected {expected!r}")
        for dataset, attrs in FIELD_ARRAY_V1_DATASET_ATTRS.items():
            if dataset == "phi" and dataset not in handle:
                continue
            for attr_name, expected in attrs.items():
                actual = handle[dataset].attrs.get(attr_name)
                if isinstance(actual, bytes):
                    actual = actual.decode("utf-8")
                if actual != expected:
                    raise ValueError(f"{path}: dataset {dataset} must have {attr_name}={expected!r}")
        mask = np.array(handle["valid_mask"], dtype=np.uint8)
        if mask.shape != shape:
            raise ValueError(f"{path}: valid_mask shape {mask.shape}, expected {shape}")
        if not np.all((mask == 0) | (mask == 1)):
            raise ValueError(f"{path}: valid_mask contains values other than 0/1")
        for name in ("Ex", "Ey", "Ez", "phi"):
            if name not in handle:
                if name == "phi":
                    continue
                raise ValueError(f"{path}: missing dataset {name}")
            values = np.array(handle[name], dtype=float)
            if values.shape != shape:
                raise ValueError(f"{path}: {name} shape {values.shape}, expected {shape}")
            if np.any((mask == 1) & ~np.isfinite(values)):
                raise ValueError(f"{path}: {name} has non-finite values at valid nodes")
            if np.any((mask == 0) & ~np.isnan(values)):
                raise ValueError(f"{path}: {name} has finite values at invalid nodes")
        return f"{path}: {mode}, shape={shape}, valid_nodes={int(np.sum(mask))}/{mask.size}"


def legacy_to_v1(input_path: Path, output_path: Path, overwrite: bool) -> None:
    if output_path.exists() and not overwrite:
        raise FileExistsError(f"{output_path} exists; pass --overwrite to replace it")
    with h5py.File(input_path, "r") as src:
        if _attr(src, "field_array_format_version") is not None:
            raise ValueError("input is already versioned; conversion only accepts legacy unversioned files")
        x = np.array(src["x"], dtype=float)
        y = np.array(src["y"], dtype=float)
        z = np.array(src["z"], dtype=float)
        for name, values in (("x", x), ("y", y), ("z", z)):
            _check_axis(values, name)
        shape = (x.size, y.size, z.size)

        def legacy_field(name: str) -> np.ndarray:
            values = np.array(src[name], dtype=float)
            if values.size != x.size * y.size * z.size:
                raise ValueError(f"{name}: legacy dataset size does not match axes")
            if not np.all(np.isfinite(values)):
                raise ValueError(f"{name}: legacy data must be finite for all-valid conversion")
            return values.ravel(order="C").reshape(shape, order="F")

        fields = {name: legacy_field(name) for name in ("Ex", "Ey", "Ez")}
        if "phi" in src:
            fields["phi"] = legacy_field("phi")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(output_path, "w") as dst:
        for name, expected in FIELD_ARRAY_V1_REQUIRED_ATTRS.items():
            dst.attrs[name] = expected
        dst.attrs["icarion_version"] = "unknown"
        dst.attrs["git_hash"] = "unknown"
        dst.attrs["source_backend"] = "legacy_conversion"
        for name, values in (("x", x), ("y", y), ("z", z)):
            dset = dst.create_dataset(name, data=values)
            dset.attrs["units"] = "m"
        for name, values in fields.items():
            dset = dst.create_dataset(name, data=values)
            dset.attrs["units"] = "V" if name == "phi" else "V/m"
            if name in ("Ex", "Ey", "Ez"):
                dset.attrs["component"] = name[1]
        dst.create_dataset("valid_mask", data=np.ones(shape, dtype=np.uint8))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    if args.output is None:
        print(inspect(args.input))
        return 0
    legacy_to_v1(args.input, args.output, args.overwrite)
    print(inspect(args.output))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
