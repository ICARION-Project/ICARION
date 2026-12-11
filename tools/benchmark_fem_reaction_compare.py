#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Compare diagnostic field samples from two identical FEM scaling fixtures."""
from __future__ import annotations

import argparse
import json

import h5py
import numpy as np


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference")
    parser.add_argument("candidate")
    parser.add_argument("--rtol", type=float, default=1e-10)
    parser.add_argument("--atol", type=float, default=1e-14, help="Absolute field tolerance [V/m]")
    args = parser.parse_args()
    if not np.isfinite(args.rtol) or not np.isfinite(args.atol) or min(args.rtol, args.atol) < 0:
        parser.error("Tolerances must be finite and nonnegative")
    stages = []
    with h5py.File(args.reference) as reference, h5py.File(args.candidate) as candidate:
        key = "metadata/config/space_charge_coupling_sha256"
        if reference[key][()] != candidate[key][()]:
            raise ValueError("Different mesh/electrode contracts cannot be compared")
        for key in ("trajectory/positions", "trajectory/time"):
            if not np.array_equal(reference[key][:], candidate[key][:]):
                raise ValueError(f"Different benchmark fixtures: {key}")
        left = reference["benchmark_field_samples"]
        right = candidate["benchmark_field_samples"]
        if len(left) == 0 or set(left) != set(right):
            raise ValueError("Missing or inconsistent benchmark stages")
        for name in sorted(left):
            expected, actual = left[name][:], right[name][:]
            if (expected.shape != actual.shape or expected.ndim != 2
                    or expected.shape[1] != 3 or expected.shape[0] == 0):
                raise ValueError(f"Invalid field sample dimensions in {name}")
            if not np.all(np.isfinite(expected)) or not np.all(np.isfinite(actual)):
                raise ValueError(f"Non-finite fields in {name}")
            np.testing.assert_allclose(actual, expected, rtol=args.rtol, atol=args.atol)
            error = actual - expected
            norm = float(np.linalg.norm(expected))
            stages.append({
                "stage": name,
                "bitwise_equal": bool(np.array_equal(expected, actual)),
                "max_absolute_error_V_per_m": float(np.max(np.abs(error))),
                "relative_l2_error": float(np.linalg.norm(error)) / norm if norm else None,
            })
    print(json.dumps({"reference": args.reference, "candidate": args.candidate,
                      "rtol": args.rtol, "atol_V_per_m": args.atol,
                      "passed": True, "stages": stages}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
