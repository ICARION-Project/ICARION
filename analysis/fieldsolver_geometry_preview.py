#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Preview FieldSolver geometry from a public config without solving fields."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

try:
    from analysis.plot_aspect import apply_plot_aspect
except ModuleNotFoundError:
    from plot_aspect import apply_plot_aspect


def load_config(path: Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    return data.get("fieldsolver", data)


def load_geometry(config_path: Path, config: dict) -> dict:
    if "type" in config:
        geometry = dict(config)
        if "mesh_file" in geometry:
            geometry["mesh_file"] = str(resolve(config_path, geometry["mesh_file"]).resolve())
        return geometry
    geometry = config["geometry"]
    if geometry.get("source", "inline") != "file":
        return geometry
    geometry_path = resolve(config_path, geometry["path"])
    loaded = json.loads(geometry_path.read_text(encoding="utf-8"))
    if "mesh_file" in loaded:
        loaded["mesh_file"] = str(resolve(geometry_path, loaded["mesh_file"]).resolve())
    return loaded


def resolve(path: Path, maybe_relative: str) -> Path:
    candidate = Path(maybe_relative)
    return candidate if candidate.is_absolute() else path.parent / candidate


def plot_rotational(config: dict, output: Path | None, aspect: str) -> None:
    geometry = config["geometry"]
    domain = geometry["domain"]
    r_min = float(domain["r_min_m"])
    r_max = float(domain["r_max_m"])
    z_min = float(domain["z_min_m"])
    z_max = float(domain["z_max_m"])

    fig, ax = plt.subplots(figsize=(8.5, 4.8), constrained_layout=True)
    ax.fill([r_min, r_max, r_max, r_min], [z_min, z_min, z_max, z_max], color="0.96")
    ax.plot([r_min, r_max, r_max, r_min, r_min], [z_min, z_min, z_max, z_max, z_min], "k-", lw=1.5)

    for electrode in geometry.get("electrodes", []):
        region = electrode.get("region")
        if not isinstance(region, dict):
            continue
        surface = region.get("surface")
        if surface in {"r_min", "r_max"}:
            r = r_min if surface == "r_min" else r_max
            ax.plot([r, r], [region.get("z_min_m", z_min), region.get("z_max_m", z_max)], lw=4, label=electrode["id"])
        elif surface in {"z_min", "z_max"}:
            z = z_min if surface == "z_min" else z_max
            ax.plot([region.get("r_min_m", r_min), region.get("r_max_m", r_max)], [z, z], lw=4, label=electrode["id"])

    for boundary in config.get("boundaries", []):
        target = boundary.get("target")
        if target == "r_min" and r_min > 0.0:
            ax.plot([r_min, r_min], [z_min, z_max], lw=3, label=f"r_min {boundary['type']}")
        elif target == "r_max":
            ax.plot([r_max, r_max], [z_min, z_max], lw=3, label=f"r_max {boundary['type']}")
        elif target == "z_min":
            ax.plot([r_min, r_max], [z_min, z_min], lw=3, label=f"z_min {boundary['type']}")
        elif target == "z_max":
            ax.plot([r_min, r_max], [z_max, z_max], lw=3, label=f"z_max {boundary['type']}")

    for electrode in geometry.get("embedded_electrodes", []):
        if electrode["type"] == "disk":
            z0 = float(electrode["z_center_m"])
            dz = 0.5 * float(electrode["thickness_m"])
            r0 = float(electrode["r_min_m"])
            r1 = float(electrode["r_max_m"])
            z0, z1 = z0 - dz, z0 + dz
        else:
            r0 = float(electrode.get("r_min_m", 0.0))
            r1 = float(electrode.get("r_max_m", electrode.get("r_max_m", 0.0)))
            z0 = float(electrode["z_min_m"])
            z1 = float(electrode["z_max_m"])
        ax.fill([r0, r1, r1, r0], [z0, z0, z1, z1], alpha=0.25, label=electrode["id"])

    ax.set_xlabel("r [m]")
    ax.set_ylabel("z [m]")
    ax.set_title("Rotational FieldSolver geometry")
    apply_plot_aspect(
        ax,
        np.array([r_min, r_max]),
        np.array([z_min, z_max]),
        aspect,
    )
    if ax.get_legend_handles_labels()[0]:
        ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), fontsize=8)
    save_or_show(fig, output)


def read_gmsh_mesh(mesh_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    lines = mesh_path.read_text(encoding="utf-8").splitlines()
    nodes: dict[int, tuple[float, float, float]] = {}
    lines_2: list[tuple[int, int]] = []
    line_tags: list[int] = []
    triangles: list[tuple[int, int, int]] = []
    triangle_tags: list[int] = []
    idx = 0
    while idx < len(lines):
        line = lines[idx].strip()
        idx += 1
        if line == "$Nodes":
            n_nodes = int(lines[idx].strip())
            idx += 1
            for _ in range(n_nodes):
                vals = lines[idx].split()
                idx += 1
                nodes[int(vals[0])] = (float(vals[1]), float(vals[2]), float(vals[3]))
        elif line == "$Elements":
            n_elements = int(lines[idx].strip())
            idx += 1
            for _ in range(n_elements):
                vals = [int(item) for item in lines[idx].split()]
                idx += 1
                etype = vals[1]
                n_tags = vals[2]
                physical = vals[3] if n_tags >= 1 else 0
                start = 3 + n_tags
                if etype == 1:
                    lines_2.append((vals[start], vals[start + 1]))
                    line_tags.append(physical)
                elif etype == 2:
                    triangles.append((vals[start], vals[start + 1], vals[start + 2]))
                    triangle_tags.append(physical)
    points = np.array([nodes[key] for key in sorted(nodes)], dtype=float)
    node_to_local = {node_id: idx for idx, node_id in enumerate(sorted(nodes))}
    seg = np.array([[node_to_local[n] for n in edge] for edge in lines_2], dtype=int)
    tri = np.array([[node_to_local[n] for n in face] for face in triangles], dtype=int)
    return points, seg, np.array(line_tags, dtype=int), tri, np.array(triangle_tags, dtype=int)


def is_rz_mesh(points: np.ndarray) -> bool:
    spans = points.max(axis=0) - points.min(axis=0)
    return spans[2] <= 1e-12 * max(float(spans[0]), float(spans[1]), 1.0)


def plot_imported_rz(mesh_path: Path,
                     points: np.ndarray,
                     segments: np.ndarray,
                     line_tags: np.ndarray,
                     triangles: np.ndarray,
                     triangle_tags: np.ndarray,
                     output: Path | None,
                     aspect: str) -> None:
    fig, ax = plt.subplots(figsize=(7.0, 5.2), constrained_layout=True)
    rz = points[:, :2]
    if triangles.size:
        polys = [rz[tri] for tri in triangles]
        collection = PolyCollection(polys, linewidths=0.35, edgecolors="0.75", alpha=0.35)
        collection.set_array(triangle_tags.astype(float))
        collection.set_cmap("Greys")
        ax.add_collection(collection)
    if segments.size:
        lines = [rz[edge] for edge in segments]
        boundary = LineCollection(lines, linewidths=2.0)
        boundary.set_array(line_tags.astype(float))
        boundary.set_cmap("tab20")
        ax.add_collection(boundary)
        fig.colorbar(boundary, ax=ax, shrink=0.85, label="line physical tag")
    ax.autoscale()
    apply_plot_aspect(ax, rz[:, 0], rz[:, 1], aspect)
    ax.set_xlabel("r [m]")
    ax.set_ylabel("z [m]")
    ax.set_title(f"Imported RZ mesh boundary groups: {mesh_path.name}")
    save_or_show(fig, output)


def plot_imported(
    config_path: Path,
    config: dict,
    output: Path | None,
    aspect: str,
) -> None:
    mesh_path = resolve(config_path, config["geometry"]["mesh_file"])
    points, segments, line_tags, triangles, triangle_tags = read_gmsh_mesh(mesh_path)
    if is_rz_mesh(points):
        plot_imported_rz(
            mesh_path,
            points,
            segments,
            line_tags,
            triangles,
            triangle_tags,
            output,
            aspect,
        )
        return
    fig = plt.figure(figsize=(7.0, 5.2), constrained_layout=True)
    ax = fig.add_subplot(111, projection="3d")
    faces = [points[tri] for tri in triangles]
    collection = Poly3DCollection(faces, linewidths=0.6, edgecolors="k", alpha=0.72)
    collection.set_array(triangle_tags.astype(float))
    collection.set_cmap("tab20")
    ax.add_collection3d(collection)
    fig.colorbar(collection, ax=ax, shrink=0.75, label="physical tag")
    mins = points.min(axis=0)
    maxs = points.max(axis=0)
    center = 0.5 * (mins + maxs)
    radius = 0.55 * float(np.max(maxs - mins))
    ax.set_xlim(center[0] - radius, center[0] + radius)
    ax.set_ylim(center[1] - radius, center[1] + radius)
    ax.set_zlim(center[2] - radius, center[2] + radius)
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_zlabel("z [m]")
    ax.set_title(f"Imported mesh boundary groups: {mesh_path.name}")
    save_or_show(fig, output)


def save_or_show(fig: plt.Figure, output: Path | None) -> None:
    if output is None:
        plt.show()
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180)
    print(f"wrote {output}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument(
        "--aspect",
        choices=("adaptive", "equal", "auto"),
        default="adaptive",
        help=(
            "2D display aspect: adaptive preserves equal scale unless the "
            "physical span ratio exceeds 4"
        ),
    )
    args = parser.parse_args()

    config = load_config(args.config)
    geometry = load_geometry(args.config, config)
    plot_config = dict(config)
    plot_config["geometry"] = geometry
    if geometry["type"] == "rotational_symmetric":
        plot_rotational(plot_config, args.output, args.aspect)
    elif geometry["type"] == "imported_mesh":
        plot_imported(args.config, plot_config, args.output, args.aspect)
    else:
        raise ValueError(f"Unsupported geometry type: {geometry['type']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
