# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pytest

from analysis.fieldsolver_fieldarray_io import (
    extract_plane,
    load_cartesian_fieldarray,
    nearest_axis_index,
    select_plane,
)
from analysis.plot_aspect import choose_plot_aspect


def encoded_values(nx: int = 2, ny: int = 3, nz: int = 4) -> np.ndarray:
    ix, iy, iz = np.meshgrid(
        np.arange(nx),
        np.arange(ny),
        np.arange(nz),
        indexing="ij",
    )
    return 10000.0 * ix + 100.0 * iy + iz


def write_cartesian(
    path: Path,
    *,
    values: np.ndarray | None = None,
    mask: np.ndarray | None = None,
    legacy_flat: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    x = np.array([-0.2, 0.4])
    y = np.array([-0.3, 0.1, 0.8])
    z = np.array([-0.7, -0.2, 0.25, 0.9])
    field = encoded_values() if values is None else values
    valid_mask = np.ones((2, 3, 4), dtype=np.uint8) if mask is None else mask

    def disk_data(array: np.ndarray) -> np.ndarray:
        if not legacy_flat:
            return array
        # Historical internal storage used ix + nx * (iy + ny * iz).
        return array.transpose(2, 1, 0).reshape(-1)

    with h5py.File(path, "w") as handle:
        if not legacy_flat:
            handle.attrs["icarion_artifact_type"] = "field_array"
            handle.attrs["field_array_format_version"] = "1.0.0"
        handle.attrs["unknown_optional_attribute"] = "harmless"
        handle.create_dataset("x", data=x)
        handle.create_dataset("y", data=y)
        handle.create_dataset("z", data=z)
        handle.create_dataset("phi", data=disk_data(field))
        handle.create_dataset("Ex", data=disk_data(field + 1.0))
        handle.create_dataset("Ey", data=disk_data(field + 2.0))
        handle.create_dataset("Ez", data=disk_data(field + 3.0))
        handle.create_dataset("valid_mask", data=disk_data(valid_mask))
    return x, y, z, field


def test_modern_fieldarray_preserves_xyz_indexing_and_planes(tmp_path: Path) -> None:
    path = tmp_path / "modern.h5"
    mask = np.ones((2, 3, 4), dtype=np.uint8)
    mask[1, 2, 3] = 0
    x, y, z, expected = write_cartesian(path, mask=mask)

    field = load_cartesian_fieldarray(path)

    assert field.shape == (2, 3, 4)
    assert field.phi is not None
    np.testing.assert_array_equal(field.phi, expected)
    assert field.phi[1, 2, 3] == 10203.0
    assert not field.valid_mask[1, 2, 3]
    assert field.legacy_datasets == frozenset()
    np.testing.assert_array_equal(extract_plane(field.phi, "xy", 2), expected[:, :, 2])
    np.testing.assert_array_equal(extract_plane(field.phi, "xz", 1), expected[:, 1, :])
    np.testing.assert_array_equal(extract_plane(field.phi, "yz", 0), expected[0, :, :])
    np.testing.assert_array_equal(field.x, x)
    np.testing.assert_array_equal(field.y, y)
    np.testing.assert_array_equal(field.z, z)
    assert field.metadata["unknown_optional_attribute"] == "harmless"


def test_legacy_flat_x_fastest_buffer_is_reconstructed(tmp_path: Path) -> None:
    path = tmp_path / "legacy.h5"
    _, _, _, expected = write_cartesian(path, legacy_flat=True)

    field = load_cartesian_fieldarray(path)

    np.testing.assert_array_equal(field.phi, expected)
    np.testing.assert_array_equal(field.Ex, expected + 1.0)
    assert field.legacy_datasets == frozenset({"phi", "Ex", "Ey", "Ez", "valid_mask"})


def test_transposed_modern_dataset_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "transposed.h5"
    values = encoded_values().transpose(2, 1, 0)
    write_cartesian(path, values=values)

    with pytest.raises(
        ValueError,
        match=r"Dataset Ex has shape \(4, 3, 2\).*expected Cartesian shape \(2, 3, 4\)",
    ):
        load_cartesian_fieldarray(path)


def test_unsupported_dataset_rank_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "bad-rank.h5"
    write_cartesian(path)
    with h5py.File(path, "a") as handle:
        del handle["Ey"]
        handle.create_dataset("Ey", data=np.zeros((2, 3, 2, 2)))

    with pytest.raises(
        ValueError,
        match=r"Dataset Ey has shape \(2, 3, 2, 2\).*axis lengths x=2, y=3, z=4",
    ):
        load_cartesian_fieldarray(path)


def test_mismatched_mask_shape_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "bad-mask.h5"
    write_cartesian(path, mask=np.ones((2, 4, 3), dtype=np.uint8))

    with pytest.raises(
        ValueError,
        match=r"Dataset valid_mask has shape \(2, 4, 3\).*axis lengths x=2, y=3, z=4",
    ):
        load_cartesian_fieldarray(path)


def test_wrong_legacy_flat_size_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "bad-flat.h5"
    write_cartesian(path, legacy_flat=True)
    with h5py.File(path, "a") as handle:
        del handle["Ez"]
        handle.create_dataset("Ez", data=np.arange(23.0))

    with pytest.raises(
        ValueError,
        match=r"Dataset Ez has shape \(23,\).*legacy flat buffer with 24 elements",
    ):
        load_cartesian_fieldarray(path)


def test_missing_axis_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "missing-axis.h5"
    write_cartesian(path)
    with h5py.File(path, "a") as handle:
        del handle["y"]

    with pytest.raises(ValueError, match="Missing Cartesian axis dataset y"):
        load_cartesian_fieldarray(path)


def test_nearest_coordinate_selection_reports_requested_and_actual(tmp_path: Path) -> None:
    path = tmp_path / "selection.h5"
    write_cartesian(path)
    field = load_cartesian_fieldarray(path)

    assert nearest_axis_index(field.z, 0.2) == 2
    selection = select_plane(field, "xy", 0.2)
    assert selection.fixed_axis == "z"
    assert selection.index == 2
    assert selection.requested_coordinate == 0.2
    assert selection.actual_coordinate == 0.25
    assert selection.coordinate_difference == pytest.approx(0.05)
    assert selection.array_indices == "[:, :, 2]"

    with pytest.warns(UserWarning, match="outside axis bounds"):
        assert nearest_axis_index(field.x, 10.0) == 1


def test_adaptive_aspect_keeps_regular_planes_and_expands_long_cylinders() -> None:
    equal_aspect, regular_ratio = choose_plot_aspect(
        np.linspace(-0.01, 0.01, 5),
        np.linspace(-0.02, 0.02, 5),
        "adaptive",
    )
    auto_aspect, cylinder_ratio = choose_plot_aspect(
        np.linspace(0.0, 0.005, 5),
        np.linspace(0.0, 0.12, 5),
        "adaptive",
    )

    assert equal_aspect == "equal"
    assert regular_ratio == pytest.approx(2.0)
    assert auto_aspect == "auto"
    assert cylinder_ratio == pytest.approx(24.0)
    assert choose_plot_aspect(
        np.linspace(0.0, 0.005, 5),
        np.linspace(0.0, 0.12, 5),
        "equal",
    )[0] == "equal"
