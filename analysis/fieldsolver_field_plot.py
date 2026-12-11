#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Plot ICARION FieldSolver Cartesian FieldArray or native RZ outputs."""

from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np

try:
    from analysis.plot_aspect import apply_plot_aspect
except ModuleNotFoundError:
    from plot_aspect import apply_plot_aspect

try:
    from analysis.fieldsolver_fieldarray_io import (
        PLANE_AXES,
        CartesianFieldArray,
        PlaneSelection,
        extract_plane,
        load_cartesian_fieldarray,
        nearest_axis_index,
        select_plane,
    )
except ModuleNotFoundError:
    from fieldsolver_fieldarray_io import (  # type: ignore[no-redef]
        PLANE_AXES,
        CartesianFieldArray,
        PlaneSelection,
        extract_plane,
        load_cartesian_fieldarray,
        nearest_axis_index,
        select_plane,
    )

COMPONENT_UNITS = {
    "phi": "V",
    "Ex": "V/m",
    "Ey": "V/m",
    "Ez": "V/m",
    "Er": "V/m",
    "Eabs": "V/m",
}


def detect_kind(path: Path) -> str:
    with h5py.File(path, "r") as handle:
        keys = set(handle.keys())
    if {"r", "z", "Er", "Ez"}.issubset(keys):
        return "rz"
    if {"x", "y", "z", "Ex", "Ey", "Ez"}.issubset(keys):
        return "cartesian"
    raise ValueError(f"Cannot detect FieldSolver output kind from datasets in {path}")


def load_cartesian(path: Path) -> dict[str, np.ndarray]:
    """Compatibility wrapper returning correctly indexed Cartesian arrays."""
    return load_cartesian_fieldarray(path).as_dict()


def load_rz(path: Path) -> dict[str, np.ndarray]:
    with h5py.File(path, "r") as handle:
        return {
            "r": np.asarray(handle["r"], dtype=float),
            "z": np.asarray(handle["z"], dtype=float),
            "phi": np.asarray(handle["phi"], dtype=float),
            "Er": np.asarray(handle["Er"], dtype=float),
            "Ez": np.asarray(handle["Ez"], dtype=float),
        }


def cartesian_slice(
    data: dict[str, np.ndarray],
    component: str,
    plane: str,
    value: float | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, str, str]:
    """Compatibility wrapper for callers using the previous plotting API."""
    plane_map = {"z": "xy", "y": "xz", "x": "yz"}
    explicit = plane_map.get(plane, plane)
    if explicit not in PLANE_AXES:
        raise ValueError("plane must be xy, xz, yz, x, y, or z")
    horizontal, vertical, fixed = PLANE_AXES[explicit]
    axis = data[fixed]
    requested = float(axis[axis.size // 2]) if value is None else value
    index = nearest_axis_index(axis, requested)
    values = extract_plane(data[component], explicit, index)
    return (
        data[horizontal],
        data[vertical],
        values,
        f"{horizontal} [m]",
        f"{vertical} [m]",
    )


def _selection_text(selection: PlaneSelection) -> str:
    return (
        f"requested {selection.fixed_axis}={selection.requested_coordinate:.12g} m; "
        f"index={selection.index}; actual={selection.actual_coordinate:.12g} m; "
        f"difference={selection.coordinate_difference:+.6g} m; "
        f"indices={selection.array_indices}"
    )


def _print_selection(selection: PlaneSelection, valid_fraction: float) -> None:
    print(_selection_text(selection))
    print(f"valid fraction={valid_fraction:.6f}")


def _masked_plane(
    field: CartesianFieldArray,
    component: str,
    selection: PlaneSelection,
) -> tuple[np.ndarray, np.ndarray]:
    values = extract_plane(field.component(component), selection.plane, selection.index)
    valid = extract_plane(field.valid_mask, selection.plane, selection.index).copy()
    masked = np.ma.masked_where(~valid | ~np.isfinite(values), values)
    return masked, valid


def _color_limits(
    values: np.ma.MaskedArray,
    robust_percentile: float | None,
) -> dict[str, float]:
    if robust_percentile is None:
        return {}
    if not 0.0 <= robust_percentile < 50.0:
        raise ValueError("--robust-percentile must be in [0, 50)")
    finite = values.compressed()
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return {}
    low, high = np.percentile(
        finite,
        [robust_percentile, 100.0 - robust_percentile],
    )
    if low == high:
        return {}
    return {"vmin": float(low), "vmax": float(high)}


def _plot_scalar_slice(
    field: CartesianFieldArray,
    args: argparse.Namespace,
    selection: PlaneSelection,
) -> plt.Figure:
    horizontal, vertical, _ = PLANE_AXES[selection.plane]
    values, valid = _masked_plane(field, args.component, selection)
    fig, ax = plt.subplots(figsize=(6.5, 5.2), constrained_layout=True)
    # pcolormesh expects rows on the vertical axis and columns on the
    # horizontal axis; transpose only here at the rendering boundary.
    image = ax.pcolormesh(
        field.axis(horizontal),
        field.axis(vertical),
        values.T,
        shading="auto",
        cmap=args.cmap,
        **_color_limits(values, args.robust_percentile),
    )
    units = COMPONENT_UNITS[args.component]
    fig.colorbar(image, ax=ax, label=f"{args.component} [{units}]")
    ax.set_xlabel(f"{horizontal} [m]")
    ax.set_ylabel(f"{vertical} [m]")
    apply_plot_aspect(
        ax,
        field.axis(horizontal),
        field.axis(vertical),
        args.aspect,
    )
    ax.set_title(
        f"{args.component} on {selection.plane} at "
        f"{selection.fixed_axis}={selection.actual_coordinate:.6g} m"
    )
    _print_selection(selection, float(np.mean(valid)))
    return fig


def _vector_components(
    field: CartesianFieldArray,
    plane: str,
) -> tuple[np.ndarray, np.ndarray]:
    if plane == "xy":
        return field.Ex, field.Ey
    if plane == "xz":
        return field.Ex, field.Ez
    return field.Ey, field.Ez


def _plot_vector_slice(
    field: CartesianFieldArray,
    args: argparse.Namespace,
    selection: PlaneSelection,
) -> plt.Figure:
    horizontal, vertical, _ = PLANE_AXES[selection.plane]
    first, second = _vector_components(field, selection.plane)
    u = extract_plane(first, selection.plane, selection.index)
    v = extract_plane(second, selection.plane, selection.index)
    valid = extract_plane(field.valid_mask, selection.plane, selection.index).copy()
    valid &= np.isfinite(u) & np.isfinite(v)
    density = args.vector_density
    if density < 1:
        raise ValueError("--vector-density must be at least 1")
    hs = slice(None, None, density)
    vs = slice(None, None, density)
    sampled_valid = valid[hs, vs]
    sampled_u = np.where(sampled_valid, u[hs, vs], np.nan)
    sampled_v = np.where(sampled_valid, v[hs, vs], np.nan)
    hx, vy = np.meshgrid(
        field.axis(horizontal)[hs],
        field.axis(vertical)[vs],
        indexing="ij",
    )

    fig, ax = plt.subplots(figsize=(6.5, 5.2), constrained_layout=True)
    ax.quiver(
        hx[sampled_valid],
        vy[sampled_valid],
        sampled_u[sampled_valid],
        sampled_v[sampled_valid],
        angles="xy",
        scale_units="xy",
        scale=args.vector_scale,
    )
    ax.set_xlabel(f"{horizontal} [m]")
    ax.set_ylabel(f"{vertical} [m]")
    apply_plot_aspect(
        ax,
        field.axis(horizontal),
        field.axis(vertical),
        args.aspect,
    )
    ax.set_title(
        f"E vectors on {selection.plane} at "
        f"{selection.fixed_axis}={selection.actual_coordinate:.6g} m"
    )
    _print_selection(selection, float(np.mean(valid)))
    return fig


def _line_indices(
    field: CartesianFieldArray,
    profile_axis: str,
    requested: dict[str, float | None],
) -> tuple[tuple[object, object, object], str]:
    indices: list[object] = []
    details: list[str] = []
    for axis_name in ("x", "y", "z"):
        if axis_name == profile_axis:
            indices.append(slice(None))
            continue
        axis = field.axis(axis_name)
        coordinate = requested[axis_name]
        wanted = float(axis[axis.size // 2]) if coordinate is None else float(coordinate)
        index = nearest_axis_index(axis, wanted)
        indices.append(index)
        details.append(
            f"{axis_name}: requested={wanted:.12g} m, index={index}, "
            f"actual={axis[index]:.12g} m, difference={axis[index] - wanted:+.6g} m"
        )
    return tuple(indices), "; ".join(details)


def _plot_profile(
    field: CartesianFieldArray,
    args: argparse.Namespace,
) -> plt.Figure:
    profile_axis = args.profile_axis
    indices, details = _line_indices(
        field,
        profile_axis,
        {"x": args.at_x, "y": args.at_y, "z": args.at_z},
    )
    values = field.component(args.component)[indices]
    valid = field.valid_mask[indices] & np.isfinite(values)
    masked = np.ma.masked_where(~valid, values)
    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)
    ax.plot(field.axis(profile_axis), masked)
    units = COMPONENT_UNITS[args.component]
    ax.set_xlabel(f"{profile_axis} [m]")
    ax.set_ylabel(f"{args.component} [{units}]")
    ax.set_title(f"{args.component} profile along {profile_axis}")
    print(f"profile axis={profile_axis}; {details}")
    print(f"valid fraction={float(np.mean(valid)):.6f}")
    return fig


def _print_metadata(field: CartesianFieldArray) -> None:
    print(f"path: {field.path}")
    print(
        "FieldArray format version: "
        f"{field.metadata.get('field_array_format_version', 'legacy/unversioned')}"
    )
    for name in ("x", "y", "z"):
        axis = field.axis(name)
        print(
            f"{name}: count={axis.size}, bounds=[{axis[0]:.12g}, "
            f"{axis[-1]:.12g}] m"
        )
    for name in ("phi", "Ex", "Ey", "Ez", "valid_mask"):
        array = field.phi if name == "phi" else getattr(field, name)
        print(f"{name}: {'missing' if array is None else array.shape}")
    displayed = {"field_array_format_version"}
    for name in (
        "fem_element_order",
        "geometric_element_order",
        "potential_basis",
        "field_source",
        "source_backend",
        "solver_tolerance",
        "solver_max_iterations",
        "solver_iterations",
        "solver_relative_residual",
        "git_hash",
        "icarion_version",
    ):
        if name in field.metadata:
            print(f"{name}: {field.metadata[name]}")
            displayed.add(name)
    for name in sorted(field.metadata.keys() - displayed):
        print(f"{name}: {field.metadata[name]}")
    if field.legacy_datasets:
        print(f"legacy flat datasets: {', '.join(sorted(field.legacy_datasets))}")


def plot_cartesian(args: argparse.Namespace) -> None:
    field = load_cartesian_fieldarray(args.input)
    if args.print_metadata:
        _print_metadata(field)
    if args.plot == "profile":
        fig = _plot_profile(field, args)
    else:
        coordinate = args.at
        if args.value is not None:
            if coordinate is not None:
                raise ValueError("--at and deprecated --value cannot be used together")
            warnings.warn("--value is deprecated; use --at", DeprecationWarning, stacklevel=2)
            coordinate = args.value
        selection = select_plane(field, args.plane, coordinate)
        fig = (
            _plot_vector_slice(field, args, selection)
            if args.plot == "vectors"
            else _plot_scalar_slice(field, args, selection)
        )
    save_or_show(fig, args.output)


def plot_rz(args: argparse.Namespace) -> None:
    data = load_rz(args.input)
    component = args.component
    if component == "Eabs":
        values = np.sqrt(data["Er"] ** 2 + data["Ez"] ** 2)
    elif component == "Ex":
        values = data["Er"]
        component = "Er"
    else:
        values = data[component]
    fig, ax = plt.subplots(figsize=(6.5, 5.2), constrained_layout=True)
    image = ax.pcolormesh(
        data["r"],
        data["z"],
        np.ma.masked_invalid(values).T,
        shading="auto",
        cmap=args.cmap,
    )
    fig.colorbar(image, ax=ax, label=f"{component} [{COMPONENT_UNITS[component]}]")
    ax.set_xlabel("r [m]")
    ax.set_ylabel("z [m]")
    apply_plot_aspect(ax, data["r"], data["z"], args.aspect)
    ax.set_title(f"RZ {component}")
    save_or_show(fig, args.output)


def save_or_show(fig: plt.Figure, output: Path | None) -> None:
    if output is None:
        plt.show()
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180)
    plt.close(fig)
    print(f"wrote {output}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--kind", choices=("auto", "cartesian", "rz"), default="auto")
    parser.add_argument(
        "--component",
        default="phi",
        choices=("phi", "Ex", "Ey", "Ez", "Er", "Eabs"),
    )
    parser.add_argument(
        "--plane",
        choices=("xy", "xz", "yz", "x", "y", "z"),
        default="xz",
        help="Physical plane; x/y/z are deprecated fixed-axis aliases",
    )
    parser.add_argument(
        "--at",
        type=float,
        default=None,
        help="Requested plane coordinate [m]",
    )
    parser.add_argument("--value", type=float, default=None, help=argparse.SUPPRESS)
    parser.add_argument("--plot", choices=("scalar", "vectors", "profile"), default="scalar")
    parser.add_argument("--profile-axis", choices=("x", "y", "z"), default="z")
    parser.add_argument("--at-x", type=float, default=None)
    parser.add_argument("--at-y", type=float, default=None)
    parser.add_argument("--at-z", type=float, default=None)
    parser.add_argument("--vector-density", type=int, default=2)
    parser.add_argument("--vector-scale", type=float, default=None)
    parser.add_argument("--robust-percentile", type=float, default=None)
    parser.add_argument("--print-metadata", action="store_true")
    parser.add_argument(
        "--aspect",
        choices=("adaptive", "equal", "auto"),
        default="adaptive",
        help=(
            "Display aspect: adaptive preserves equal scale unless the physical "
            "span ratio exceeds 4"
        ),
    )
    parser.add_argument("--cmap", default="viridis")
    parser.add_argument("--output", type=Path, default=None)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    kind = detect_kind(args.input) if args.kind == "auto" else args.kind
    if kind == "rz":
        plot_rz(args)
    else:
        plot_cartesian(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
