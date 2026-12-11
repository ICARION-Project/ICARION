#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Run v1.2 FieldSolver smoke validations against analytic plate fields."""

from __future__ import annotations

import argparse
import subprocess
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from field_array_hdf5 import load_field_array_hdf5
from fieldsolver_validation import MetricLimit, evaluate_limits, final_status

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_CASES = (
    "examples/fieldsolver/rotational_parallel_plates_fd.json",
    "examples/fieldsolver/rotational_parallel_plates_fem.json",
    "examples/fieldsolver/fem_tet_unit_cube.json",
    "examples/fieldsolver/fem_tet_external_geometry.json",
)


@dataclass(frozen=True)
class CaseResult:
    config: Path
    output: Path
    max_phi_error: float
    max_ex_error: float
    max_ey_error: float
    max_ez_error: float


def fieldsolver_binary(user_path: str | None) -> Path:
    if user_path:
        return Path(user_path)
    candidate = ROOT / "build" / "src" / "fieldsolver"
    if candidate.exists():
        return candidate
    raise SystemExit("Could not find build/src/fieldsolver; build target `fieldsolver` first.")


def load_field_array(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    return load_field_array_hdf5(path)


def expected_phi_z(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    out = np.zeros((x.size, y.size, z.size), dtype=float)
    for k, zk in enumerate(z):
        out[:, :, k] = zk
    return out


def run_case(binary: Path, config: Path) -> CaseResult:
    if config.name == "rotational_parallel_plates_fd.json":
        output = ROOT / "tmp" / "fieldsolver_examples" / "rotational_parallel_plates_fd.h5"
    elif config.name == "rotational_parallel_plates_fem.json":
        output = ROOT / "tmp" / "fieldsolver_examples" / "rotational_parallel_plates_fem.h5"
    elif config.name == "fem_tet_unit_cube.json":
        output = ROOT / "tmp" / "fieldsolver_examples" / "fem_tet_unit_cube.h5"
    elif config.name == "fem_tet_external_geometry.json":
        output = ROOT / "tmp" / "fieldsolver_examples" / "fem_tet_external_geometry.h5"
    else:
        raise ValueError(f"No expected output mapping for {config}")

    try:
        output.unlink()
    except FileNotFoundError:
        pass
    subprocess.run([str(binary), "--config", str(config)], cwd=ROOT, check=True)
    if not output.exists():
        raise RuntimeError(f"{config}: solver exited successfully but did not create expected output {output}")

    x, y, z, ex, ey, ez, phi = load_field_array(output)
    return CaseResult(
        config=config,
        output=output,
        max_phi_error=float(np.max(np.abs(phi - expected_phi_z(x, y, z)))),
        max_ex_error=float(np.max(np.abs(ex))),
        max_ey_error=float(np.max(np.abs(ey))),
        max_ez_error=float(np.max(np.abs(ez + 1.0))),
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fieldsolver", default=None, help="Path to fieldsolver executable")
    parser.add_argument("--tolerance", type=float, default=1e-6)
    parser.add_argument("configs", nargs="*", help="Optional case configs")
    args = parser.parse_args()

    binary = fieldsolver_binary(args.fieldsolver)
    configs = [ROOT / item for item in (args.configs or DEFAULT_CASES)]
    results = []
    limits = (
        MetricLimit("phi_max_abs", args.tolerance),
        MetricLimit("ex_max_abs", args.tolerance),
        MetricLimit("ey_max_abs", args.tolerance),
        MetricLimit("ez_max_abs", args.tolerance),
    )
    for config in configs:
        result = run_case(binary, config)
        evaluated = evaluate_limits(
            str(config.relative_to(ROOT)),
            result.output,
            0.0,
            {
                "phi_max_abs": result.max_phi_error,
                "ex_max_abs": result.max_ex_error,
                "ey_max_abs": result.max_ey_error,
                "ez_max_abs": result.max_ez_error,
            },
            limits,
        )
        results.append(evaluated)
        print(
            f"{evaluated.status} {config.relative_to(ROOT)} "
            f"phi={result.max_phi_error:.3e} "
            f"Ex={result.max_ex_error:.3e} "
            f"Ey={result.max_ey_error:.3e} "
            f"Ez={result.max_ez_error:.3e}"
            f"{' reason=' + evaluated.reason if evaluated.reason else ''}"
        )
    exit_code, message = final_status(results)
    print(message)
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
