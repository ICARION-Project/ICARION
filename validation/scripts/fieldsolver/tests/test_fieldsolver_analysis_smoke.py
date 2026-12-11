# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[4]
PLOTTER = ROOT / "analysis/fieldsolver_field_plot.py"
GEOMETRY_PREVIEW = ROOT / "analysis/fieldsolver_geometry_preview.py"


def write_smoke_fieldarray(path: Path) -> None:
    x = np.linspace(-0.002, 0.002, 4)
    y = np.linspace(-0.003, 0.003, 5)
    z = np.linspace(-0.004, 0.004, 6)
    x_grid, y_grid, z_grid = np.meshgrid(x, y, z, indexing="ij")
    phi = 2.0 * x_grid - 3.0 * y_grid + 0.5 * z_grid
    mask = np.ones(phi.shape, dtype=np.uint8)
    mask[0, 0, 0] = 0
    with h5py.File(path, "w") as handle:
        handle.attrs["icarion_artifact_type"] = "field_array"
        handle.attrs["field_array_format_version"] = "1.0.0"
        handle.attrs["fem_element_order"] = 2
        handle.attrs["geometric_element_order"] = 1
        handle.attrs["potential_basis"] = "quadratic_lagrange"
        handle.attrs["field_source"] = "direct_fem_gradient"
        handle.create_dataset("x", data=x)
        handle.create_dataset("y", data=y)
        handle.create_dataset("z", data=z)
        handle.create_dataset("phi", data=phi)
        handle.create_dataset("Ex", data=np.where(mask, -2.0, np.nan))
        handle.create_dataset("Ey", data=np.where(mask, 3.0, np.nan))
        handle.create_dataset("Ez", data=np.where(mask, -0.5, np.nan))
        handle.create_dataset("valid_mask", data=mask)


def run_plot(path: Path, output: Path, *arguments: str) -> subprocess.CompletedProcess[str]:
    environment = {**os.environ, "MPLBACKEND": "Agg"}
    return subprocess.run(
        [
            sys.executable,
            str(PLOTTER),
            str(path),
            "--kind",
            "cartesian",
            "--output",
            str(output),
            *arguments,
        ],
        cwd=ROOT,
        env=environment,
        check=True,
        capture_output=True,
        text=True,
    )


def test_headless_plotter_creates_slice_magnitude_and_profile_images(
    tmp_path: Path,
) -> None:
    field = tmp_path / "field.h5"
    potential = tmp_path / "potential.png"
    magnitude = tmp_path / "magnitude.png"
    profile = tmp_path / "profile.png"
    write_smoke_fieldarray(field)

    potential_result = run_plot(
        field,
        potential,
        "--component",
        "phi",
        "--plane",
        "xy",
        "--at",
        "0.0",
        "--print-metadata",
    )
    magnitude_result = run_plot(
        field,
        magnitude,
        "--component",
        "Eabs",
        "--plane",
        "xz",
        "--at",
        "0.0",
        "--robust-percentile",
        "1",
    )
    profile_result = run_plot(
        field,
        profile,
        "--component",
        "phi",
        "--plot",
        "profile",
        "--profile-axis",
        "z",
        "--at-x",
        "0.0",
        "--at-y",
        "0.0",
    )

    for image in (potential, magnitude, profile):
        assert image.is_file()
        assert image.stat().st_size > 1000
    assert "requested z=0" in potential_result.stdout
    assert "FieldArray format version: 1.0.0" in potential_result.stdout
    assert "valid fraction=" in magnitude_result.stdout
    assert "profile axis=z" in profile_result.stdout


def test_headless_geometry_preview_expands_long_rotational_domain(
    tmp_path: Path,
) -> None:
    config = tmp_path / "long-cylinder.json"
    output = tmp_path / "long-cylinder.png"
    config.write_text(
        json.dumps(
            {
                "fieldsolver": {
                    "geometry": {
                        "type": "rotational_symmetric",
                        "domain": {
                            "r_min_m": 0.0,
                            "r_max_m": 0.005,
                            "z_min_m": 0.0,
                            "z_max_m": 0.12,
                        },
                        "electrodes": [],
                    },
                    "boundaries": [],
                }
            }
        ),
        encoding="utf-8",
    )

    result = subprocess.run(
        [
            sys.executable,
            str(GEOMETRY_PREVIEW),
            str(config),
            "--output",
            str(output),
        ],
        cwd=ROOT,
        env={**os.environ, "MPLBACKEND": "Agg"},
        check=True,
        capture_output=True,
        text=True,
    )

    assert output.is_file()
    assert output.stat().st_size > 1000
    assert "display aspect=auto" in result.stdout
    assert "physical span ratio=24" in result.stdout
