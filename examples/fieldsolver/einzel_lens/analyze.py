#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Compare first forward plane crossings of the Einzel-lens tutorial beams."""
from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from analysis.fieldsolver_field_plot import load_rz
from analysis.fieldsolver_fieldarray_io import load_cartesian_fieldarray
from analysis.physics import ELEMENTARY_CHARGE_C
from analysis.trajectory import (
    active_ion_mask,
    decode_hdf5_string,
    open_trajectory,
    read_species_mass_map,
    species_masses_for_selection,
)


@dataclass
class Beam:
    time: np.ndarray
    positions: np.ndarray
    velocities: np.ndarray
    initial_positions: np.ndarray
    initial_velocities: np.ndarray
    death: np.ndarray
    masses: np.ndarray
    charges: np.ndarray
    species: np.ndarray


def load_beam(path: Path) -> Beam:
    with open_trajectory(path) as h:
        initial = [np.column_stack([h[f"ions/initial_{kind}_{axis}"][:] for axis in "xyz"])
                   for kind in ("pos", "vel")]
        if np.any(h["ions/birth_time_s"][:] != 0):
            raise ValueError("This tutorial requires all ions to be injected at t=0")
        time = h["trajectory/time"][:]
        positions = h["trajectory/positions"][:]
        velocities = h["trajectory/velocities"][:]
        if len(time) == 0 or np.any(np.diff(time) <= 0):
            raise ValueError("Missing or non-increasing trajectory times")
        if "trajectory/time_per_ion" in h:
            clocks = h["trajectory/time_per_ion"][:]
            alive = active_ion_mask(time, h["ions/death_time_s"][:])
            if not np.allclose(clocks[alive], np.broadcast_to(time[:, None], clocks.shape)[alive],
                               rtol=0, atol=1e-15):
                raise ValueError("Use synchronized trajectory output for this analysis")
        # Runtime's first saved frame is after the first step, not at t=0.
        if time[0] > 0:
            time = np.r_[0.0, time]
            positions = np.concatenate([initial[0][None], positions])
            velocities = np.concatenate([initial[1][None], velocities])
        else:
            np.testing.assert_array_equal(positions[0], initial[0])
            np.testing.assert_array_equal(velocities[0], initial[1])
        species = np.array([decode_hdf5_string(x) for x in h["ions/initial_species_id"][:]])
        beam = Beam(time, positions, velocities, *initial, h["ions/death_time_s"][:],
                    species_masses_for_selection(species, read_species_mass_map(h)),
                    h["ions/charge_C"][:], species)
    valid = active_ion_mask(beam.time, beam.death)
    if not all(np.isfinite(a[valid]).all() for a in (positions, velocities)):
        raise ValueError("Non-finite active particle state")
    return beam


def verify_initial_ensemble(reference: Beam, lens: Beam) -> None:
    for name in ("initial_positions", "initial_velocities", "masses", "charges", "species"):
        if not np.array_equal(getattr(reference, name), getattr(lens, name)):
            raise ValueError(f"Initial ensembles differ: {name}")


def crossings(beam: Beam, z_m: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """First +z crossing, with both saved endpoints still active; each ion once."""
    z = beam.positions[:, :, 2]
    alive = active_ion_mask(beam.time, beam.death)
    candidates = (z[:-1] < z_m) & (z[1:] >= z_m) & alive[:-1] & alive[1:]
    ids = np.flatnonzero(candidates.any(axis=0))
    steps = np.argmax(candidates[:, ids], axis=0) if ids.size else np.array([], dtype=int)
    fraction = (z_m - z[steps, ids]) / (z[steps + 1, ids] - z[steps, ids])
    p = beam.positions[steps, ids] + fraction[:, None] * (
        beam.positions[steps + 1, ids] - beam.positions[steps, ids])
    v = beam.velocities[steps, ids] + fraction[:, None] * (
        beam.velocities[steps + 1, ids] - beam.velocities[steps, ids])
    t = beam.time[steps] + fraction * (beam.time[steps + 1] - beam.time[steps])
    return ids, p, v, t


def sample_phi(field, points: np.ndarray) -> np.ndarray:
    """Trilinear scalar potential for the energy diagnostic, not a force model."""
    axes = (field.x, field.y, field.z)
    cells, weights = [], []
    for d, axis in enumerate(axes):
        if np.any((points[:, d] < axis[0]) | (points[:, d] > axis[-1])):
            raise ValueError("Energy sample outside the FieldArray")
        i = np.clip(np.searchsorted(axis, points[:, d], side="right") - 1, 0, len(axis) - 2)
        cells.append(i)
        weights.append((points[:, d] - axis[i]) / (axis[i + 1] - axis[i]))
    values = np.zeros(len(points))
    if field.phi is None:
        raise ValueError("Energy check requires a potential dataset")
    for corner in np.ndindex(2, 2, 2):
        index = tuple(cells[d] + corner[d] for d in range(3))
        if not np.all(field.valid_mask[index]):
            raise ValueError("Energy sample in a masked cell")
        weight = np.prod([weights[d] if corner[d] else 1 - weights[d] for d in range(3)], axis=0)
        values += weight * field.phi[index]
    return values


def metrics(beam: Beam, field, target_z_m: float, target_radius_m: float) -> tuple[dict, np.ndarray]:
    ids, p, v, times = crossings(beam, target_z_m)
    n = len(beam.initial_positions)
    radii = np.hypot(p[:, 0], p[:, 1])
    angles = np.rad2deg(np.arctan2(np.hypot(v[:, 0], v[:, 1]), v[:, 2]))
    kinetic = 0.5 * beam.masses[ids] * np.sum(v * v, axis=1) / ELEMENTARY_CHARGE_C
    initial_k = 0.5 * beam.masses[ids] * np.sum(beam.initial_velocities[ids] ** 2, axis=1) / ELEMENTARY_CHARGE_C
    delta_k = kinetic - initial_k
    initial_phi = sample_phi(field, beam.initial_positions[ids])
    target_phi = sample_phi(field, p)
    total_delta = delta_k + beam.charges[ids] / ELEMENTARY_CHARGE_C * (target_phi - initial_phi)
    count_target = int(np.count_nonzero(radii <= target_radius_m))
    report = {
        "injected": n, "crossing": len(ids), "transmission_crossing_over_injected": len(ids) / n,
        "within_target": count_target, "acceptance_target_over_injected": count_target / n,
        "target_z_m": target_z_m, "target_radius_m": target_radius_m,
        "radius_definition": "distance from the optical axis, among first forward crossings",
        "r50_m": float(np.quantile(radii, .50)) if len(ids) else None,
        "r90_m": float(np.quantile(radii, .90)) if len(ids) else None,
        "r95_m": float(np.quantile(radii, .95)) if len(ids) else None,
        "centroid_xy_m": p[:, :2].mean(axis=0).tolist() if len(ids) else None,
        "angle_median_deg": float(np.median(angles)) if len(ids) else None,
        "angle_p90_deg": float(np.quantile(angles, .90)) if len(ids) else None,
        "mean_kinetic_eV": float(np.mean(kinetic)) if len(ids) else None,
        "mean_initial_kinetic_eV": float(np.mean(initial_k)) if len(ids) else None,
        "mean_initial_phi_V": float(np.mean(initial_phi)) if len(ids) else None,
        "mean_target_phi_V": float(np.mean(target_phi)) if len(ids) else None,
        "mean_delta_kinetic_eV": float(np.mean(delta_k)) if len(ids) else None,
        "max_abs_delta_K_plus_q_phi_eV": float(np.max(np.abs(total_delta))) if len(ids) else None,
    }
    rows = np.column_stack([ids, times, p, v, radii, angles, kinetic, total_delta])
    return report, rows


def write_csv(path: Path, header: list[str], rows) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def figures(results: Path, beams: dict, rows: dict, z_planes, profiles: dict,
            target_z: float, target_radius: float, geometry: dict) -> None:
    output = results / "figures"
    output.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 240, "pdf.fonttype": 42})
    colors = {"reference": "#3975a8", "lens": "#c05238"}
    electrodes = [e for e in geometry["electrodes"] if not e["id"].startswith("gap")]
    rz = load_rz(results / "lens/field_rz.h5")
    # For this grounded-wall, positive-center geometry, the Dirichlet maximum
    # is the applied voltage. Read it from the result, including study variants.
    voltage = float(np.max(rz["phi"]))
    fig, ax = plt.subplots(figsize=(7.2, 3.4), layout="constrained")
    potential = ax.pcolormesh(rz["z"] * 1e3, rz["r"] * 1e3, rz["phi"],
                             shading="auto", cmap="viridis", vmin=0, vmax=voltage or 1)
    if voltage > 0:
        ax.contour(rz["z"] * 1e3, rz["r"] * 1e3, rz["phi"],
                   levels=voltage * np.array([.05, .2, .4, .6, .8]),
                   colors="white", linewidths=.5, alpha=.7)
    wall = geometry["domain"]["r_max_m"] * 1e3
    for e in electrodes:
        a, b = (e["region"][k] * 1e3 for k in ("z_min_m", "z_max_m"))
        ax.plot([a, b], [wall, wall], color=colors["lens"] if e["id"] == "center_lens" else "black",
                lw=5, clip_on=False)
        ax.text((a + b) / 2, wall + .35, f"{voltage:+g} V" if e["id"] == "center_lens" else "0 V",
                ha="center", va="bottom")
    ax.set(xlabel="z [mm]", ylabel="r [mm]", ylim=(0, wall + .9),
           title="Segmented RZ boundary and electrostatic potential")
    fig.colorbar(potential, ax=ax, label="Potential [V]")
    save_figure(fig, output / "01_potential")

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), sharex=True, sharey=True, layout="constrained")
    for ax, (name, beam) in zip(axes, beams.items()):
        alive = active_ion_mask(beam.time, beam.death)
        for ion in range(0, len(beam.initial_positions), max(1, len(beam.initial_positions) // 48)):
            valid = alive[:, ion]
            ax.plot(beam.positions[valid, ion, 2] * 1e3, beam.positions[valid, ion, 0] * 1e3,
                    color=colors[name], alpha=.38, lw=.6)
        for e in electrodes:
            a, b = (e["region"][k] * 1e3 for k in ("z_min_m", "z_max_m"))
            ax.axvspan(a, b, color="grey", alpha=.09)
        ax.axvline(target_z * 1e3, color="black", ls=":", lw=.9)
        ax.set(xlabel="z [mm]", title="0 V reference" if name == "reference" else f"{voltage:+g} V Einzel lens",
               xlim=(0, 30), ylim=(-1, 1))
    axes[0].set_ylabel("x [mm]")
    save_figure(fig, output / "02_trajectories")

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), layout="constrained")
    for name in beams:
        axes[0].plot(z_planes * 1e3, [p[2] * 1e3 if p[2] is not None else np.nan for p in profiles[name]],
                     color=colors[name], label=name)
        radii = np.sort(rows[name][:, 8]) * 1e3
        axes[1].step(radii, np.arange(1, len(radii) + 1) / len(radii) if len(radii) else [],
                     where="post", color=colors[name], label=name)
    axes[0].set(xlabel="Crossing plane z [mm]", ylabel="R90 among crossing ions [mm]")
    axes[1].axvline(target_radius * 1e3, color="black", ls=":", label="Target radius")
    axes[1].axhline(.9, color="grey", lw=.7)
    axes[1].set(xlabel="Radius at target [mm]", ylabel="Fraction of crossing ions", ylim=(0, 1))
    for ax in axes:
        ax.grid(alpha=.18)
        ax.legend(frameon=False)
    save_figure(fig, output / "03_focusing")


def save_figure(fig, path: Path) -> None:
    for suffix in (".png", ".pdf"):
        fig.savefig(path.with_suffix(suffix))
    plt.close(fig)


def analyze(results: Path, target_z: float = .028, target_radius: float = .0006,
            make_figures: bool = True) -> dict:
    results = results.resolve()
    beams = {name: load_beam(results / name / "trajectories.h5") for name in ("reference", "lens")}
    verify_initial_ensemble(beams["reference"], beams["lens"])
    fields = {name: load_cartesian_fieldarray(results / name / "field.h5") for name in beams}
    for axis in ("x", "y", "z", "valid_mask"):
        np.testing.assert_array_equal(getattr(fields["reference"], axis), getattr(fields["lens"], axis))
    zero_field = max(float(np.max(np.abs(getattr(fields["reference"], key)))) for key in ("Ex", "Ey", "Ez"))
    zero_phi = float(np.max(np.abs(fields["reference"].phi)))
    if zero_field > 1e-12 or zero_phi > 1e-12:
        raise ValueError("Reference field/potential is not zero within 1e-12 in SI units")
    report = {"identical_initial_ensemble": True, "reference_max_abs_field_V_per_m": zero_field,
              "reference_max_abs_phi_V": zero_phi}
    rows, profiles = {}, {}
    planes = np.linspace(.003, target_z, 101)
    header = ["ion_index", "time_s", "x_m", "y_m", "z_m", "vx_m_s", "vy_m_s", "vz_m_s",
              "radius_m", "angle_deg", "kinetic_eV", "delta_K_plus_q_phi_eV"]
    for name, beam in beams.items():
        report[name], rows[name] = metrics(beam, fields[name], target_z, target_radius)
        center_ids, _, center_v, _ = crossings(beam, .015)
        report[name]["mean_kinetic_at_center_eV"] = float(np.mean(
            0.5 * beam.masses[center_ids] * np.sum(center_v**2, axis=1) / ELEMENTARY_CHARGE_C
        )) if len(center_ids) else None
        write_csv(results / f"{name}_crossings.csv", header, rows[name])
        profiles[name] = []
        for z in planes:
            ids, p, _, _ = crossings(beam, z)
            r90 = float(np.quantile(np.hypot(p[:, 0], p[:, 1]), .9)) if len(ids) else None
            profiles[name].append((z, len(ids), r90))
        write_csv(results / f"{name}_r90_along_z.csv", ["z_m", "crossing", "r90_m"], profiles[name])
    (results / "metrics.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    if make_figures:
        geometry = json.loads((Path(__file__).parent / "geometry.json").read_text())
        figures(results, beams, rows, planes, profiles, target_z, target_radius, geometry)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path(__file__).parent / "results")
    parser.add_argument("--target-z-m", type=float, default=.028)
    parser.add_argument("--target-radius-m", type=float, default=.0006)
    args = parser.parse_args()
    if not np.isfinite(args.target_z_m) or not 0.003 <= args.target_z_m < .029:
        parser.error("Target must lie between 3 mm and the 29 mm numerical boundary")
    if not np.isfinite(args.target_radius_m) or args.target_radius_m <= 0:
        parser.error("Target radius must be finite and positive")
    print(json.dumps(analyze(args.results, args.target_z_m, args.target_radius_m), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
