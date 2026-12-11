# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Analysis-only loading and slicing helpers for Cartesian FieldArray files.

FieldArray v1 stores ``phi``, ``Ex``, ``Ey``, ``Ez``, and ``valid_mask`` as
HDF5 datasets with shape ``(nx, ny, nz)`` and indexing ``field[ix, iy, iz]``.
Modern three-dimensional datasets are therefore loaded directly.

Unversioned historical one-dimensional buffers are supported separately. Their
x-fastest index ``ix + nx * (iy + ny * iz)`` is reconstructed explicitly.
This module does not implement Runtime interpolation.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np

AXIS_NAMES = ("x", "y", "z")
FIELD_DATASETS = ("Ex", "Ey", "Ez")
PLANE_AXES = {
    "xy": ("x", "y", "z"),
    "xz": ("x", "z", "y"),
    "yz": ("y", "z", "x"),
}
LEGACY_PLANE_NAMES = {"z": "xy", "y": "xz", "x": "yz"}


@dataclass(frozen=True)
class CartesianFieldArray:
    """Cartesian arrays and metadata loaded for analysis."""

    path: Path
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    Ex: np.ndarray
    Ey: np.ndarray
    Ez: np.ndarray
    phi: np.ndarray | None
    valid_mask: np.ndarray
    metadata: dict[str, Any]
    legacy_datasets: frozenset[str]

    @property
    def shape(self) -> tuple[int, int, int]:
        return (self.x.size, self.y.size, self.z.size)

    def axis(self, name: str) -> np.ndarray:
        if name not in AXIS_NAMES:
            raise ValueError(f"axis must be one of {AXIS_NAMES}, got {name!r}")
        return getattr(self, name)

    def component(self, name: str) -> np.ndarray:
        if name == "phi":
            if self.phi is None:
                raise ValueError(f"Dataset phi is missing from {self.path}")
            return self.phi
        if name == "Eabs":
            return np.sqrt(self.Ex**2 + self.Ey**2 + self.Ez**2)
        if name not in FIELD_DATASETS:
            raise ValueError(f"unsupported Cartesian component {name!r}")
        return getattr(self, name)

    def as_dict(self) -> dict[str, np.ndarray]:
        """Return the array view expected by older analysis callers."""
        result = {
            "x": self.x,
            "y": self.y,
            "z": self.z,
            "Ex": self.Ex,
            "Ey": self.Ey,
            "Ez": self.Ez,
            "valid_mask": self.valid_mask,
        }
        if self.phi is not None:
            result["phi"] = self.phi
        return result


@dataclass(frozen=True)
class PlaneSelection:
    """Nearest-grid selection for a Cartesian plane."""

    plane: str
    fixed_axis: str
    index: int
    requested_coordinate: float
    actual_coordinate: float

    @property
    def coordinate_difference(self) -> float:
        return self.actual_coordinate - self.requested_coordinate

    @property
    def array_indices(self) -> str:
        return {
            "xy": f"[:, :, {self.index}]",
            "xz": f"[:, {self.index}, :]",
            "yz": f"[{self.index}, :, :]",
        }[self.plane]


def _decode_attribute(value: Any) -> Any:
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    return value


def _layout_error(
    name: str,
    actual_shape: tuple[int, ...],
    expected_shape: tuple[int, int, int],
) -> ValueError:
    nx, ny, nz = expected_shape
    return ValueError(
        f"Dataset {name} has shape {actual_shape}; expected Cartesian shape "
        f"{expected_shape} from axis lengths x={nx}, y={ny}, z={nz}, or a "
        f"legacy flat buffer with {nx * ny * nz} elements"
    )


def _load_axis(handle: h5py.File, name: str) -> np.ndarray:
    if name not in handle:
        present = ", ".join(sorted(handle.keys()))
        raise ValueError(f"Missing Cartesian axis dataset {name}; present datasets: {present}")
    axis = np.asarray(handle[name], dtype=float)
    if axis.ndim != 1 or axis.size == 0:
        raise ValueError(
            f"Axis dataset {name} has shape {axis.shape}; expected a non-empty 1D axis"
        )
    if not np.isfinite(axis).all():
        raise ValueError(f"Axis dataset {name} contains non-finite coordinates")
    if axis.size > 1 and not np.all(np.diff(axis) > 0.0):
        raise ValueError(f"Axis dataset {name} must be strictly increasing")
    return axis


def _load_dataset(
    handle: h5py.File,
    name: str,
    expected_shape: tuple[int, int, int],
    *,
    dtype: Any | None,
) -> tuple[np.ndarray, bool]:
    if name not in handle:
        raise ValueError(f"Missing Cartesian dataset {name}; expected shape {expected_shape}")
    raw = np.asarray(handle[name], dtype=dtype)
    if raw.ndim == 3:
        if raw.shape != expected_shape:
            raise _layout_error(name, raw.shape, expected_shape)
        return raw, False
    if raw.ndim == 1:
        expected_size = int(np.prod(expected_shape))
        if raw.size != expected_size:
            raise _layout_error(name, raw.shape, expected_shape)
        nx, ny, nz = expected_shape
        reconstructed = raw.reshape((nz, ny, nx)).transpose(2, 1, 0)
        return reconstructed, True
    raise _layout_error(name, raw.shape, expected_shape)


def load_cartesian_fieldarray(path: str | Path) -> CartesianFieldArray:
    """Load a Cartesian FieldArray without permuting modern 3D datasets."""
    field_path = Path(path)
    with h5py.File(field_path, "r") as handle:
        x = _load_axis(handle, "x")
        y = _load_axis(handle, "y")
        z = _load_axis(handle, "z")
        shape = (x.size, y.size, z.size)
        legacy: set[str] = set()

        arrays: dict[str, np.ndarray] = {}
        for name in FIELD_DATASETS:
            arrays[name], is_legacy = _load_dataset(handle, name, shape, dtype=float)
            if is_legacy:
                legacy.add(name)

        phi = None
        if "phi" in handle:
            phi, is_legacy = _load_dataset(handle, "phi", shape, dtype=float)
            if is_legacy:
                legacy.add("phi")

        versioned = (
            _decode_attribute(handle.attrs.get("icarion_artifact_type")) == "field_array"
            or "field_array_format_version" in handle.attrs
        )
        if "valid_mask" in handle:
            mask_raw, is_legacy = _load_dataset(
                handle,
                "valid_mask",
                shape,
                dtype=None,
            )
            if is_legacy:
                legacy.add("valid_mask")
            if not np.isin(mask_raw, (0, 1)).all():
                raise ValueError("Dataset valid_mask contains values other than 0 and 1")
            valid_mask = mask_raw.astype(bool)
        elif versioned:
            raise ValueError(f"Missing Cartesian dataset valid_mask; expected shape {shape}")
        else:
            valid_mask = np.ones(shape, dtype=bool)

        metadata = {name: _decode_attribute(value) for name, value in handle.attrs.items()}

    return CartesianFieldArray(
        path=field_path,
        x=x,
        y=y,
        z=z,
        Ex=arrays["Ex"],
        Ey=arrays["Ey"],
        Ez=arrays["Ez"],
        phi=phi,
        valid_mask=valid_mask,
        metadata=metadata,
        legacy_datasets=frozenset(legacy),
    )


def normalize_plane_name(plane: str) -> str:
    """Return an explicit plane name, warning for legacy fixed-axis names."""
    if plane in PLANE_AXES:
        return plane
    if plane in LEGACY_PLANE_NAMES:
        explicit = LEGACY_PLANE_NAMES[plane]
        warnings.warn(
            f"--plane {plane} is deprecated; use --plane {explicit}",
            DeprecationWarning,
            stacklevel=2,
        )
        return explicit
    raise ValueError(f"plane must be one of {tuple(PLANE_AXES)}, got {plane!r}")


def nearest_axis_index(axis: np.ndarray, coordinate: float) -> int:
    """Return the nearest index on a strictly ascending axis.

    Coordinates outside the axis bounds select the nearest endpoint and emit a
    warning so command-line analysis cannot silently imply an in-range slice.
    """
    values = np.asarray(axis, dtype=float)
    if values.ndim != 1 or values.size == 0:
        raise ValueError("nearest-axis selection requires a non-empty 1D axis")
    if not np.isfinite(coordinate):
        raise ValueError(f"requested coordinate must be finite, got {coordinate}")
    if coordinate < values[0] or coordinate > values[-1]:
        warnings.warn(
            f"requested coordinate {coordinate:.12g} is outside axis bounds "
            f"[{values[0]:.12g}, {values[-1]:.12g}]; selecting nearest endpoint",
            UserWarning,
            stacklevel=2,
        )
    return int(np.argmin(np.abs(values - coordinate)))


def select_plane(
    field: CartesianFieldArray,
    plane: str,
    coordinate: float | None,
) -> PlaneSelection:
    """Select the nearest physical plane and record requested versus actual coordinates."""
    explicit_plane = normalize_plane_name(plane)
    fixed_axis = PLANE_AXES[explicit_plane][2]
    axis = field.axis(fixed_axis)
    requested = float(axis[axis.size // 2]) if coordinate is None else float(coordinate)
    index = nearest_axis_index(axis, requested)
    return PlaneSelection(
        plane=explicit_plane,
        fixed_axis=fixed_axis,
        index=index,
        requested_coordinate=requested,
        actual_coordinate=float(axis[index]),
    )


def extract_plane(array: np.ndarray, plane: str, index: int) -> np.ndarray:
    """Extract a Cartesian plane using ``field[ix, iy, iz]`` indexing."""
    explicit_plane = normalize_plane_name(plane)
    if array.ndim != 3:
        raise ValueError(f"plane extraction requires a 3D array, got shape {array.shape}")
    if explicit_plane == "xy":
        return array[:, :, index]
    if explicit_plane == "xz":
        return array[:, index, :]
    return array[index, :, :]
