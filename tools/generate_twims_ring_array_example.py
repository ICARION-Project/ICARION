#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Generate a TWIMS ring-array FieldSolver preprocessing example."""

from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]


def linspace_count(start: float, stop: float, count: int) -> list[float]:
    if count < 2:
        return [start]
    step = (stop - start) / float(count - 1)
    return [start + step * idx for idx in range(count)]


def ring_centers(length_m: float, ring_count: int) -> list[float]:
    pitch = length_m / float(ring_count)
    return [(idx + 0.5) * pitch for idx in range(ring_count)]


def make_fieldsolver_config(args: argparse.Namespace, phase_index: int, out_dir: Path) -> dict[str, Any]:
    pitch = args.length_m / float(args.rings)
    width = args.ring_width_fraction * pitch
    centers = ring_centers(args.length_m, args.rings)
    embedded = []
    boundaries = [
        {"target": "z_min", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
        {"target": "z_max", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
        {"target": "r_max", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0},
    ]
    for idx, center in enumerate(centers):
        ring_id = f"ring_{idx:02d}"
        # Each generated solve drives one repeated phase class and grounds the
        # remaining rings. Runtime TWIMS scaling supplies the moving waveform.
        embedded.append({
            "id": ring_id,
            "type": "ring",
            "r_min_m": args.ring_r_min_m,
            "r_max_m": args.ring_r_max_m,
            "z_min_m": center - 0.5 * width,
            "z_max_m": center + 0.5 * width,
        })
        boundaries.append({
            "target": ring_id,
            "type": "dirichlet",
            "potential_V": 1.0 if idx % args.phases == phase_index else 0.0,
        })

    stem = f"twims{args.rings:02d}_phase{phase_index:02d}"
    return {
        "fieldsolver": {
            "backend": "rotational_symmetric_fd",
            "geometry": {
                "source": "inline",
                "type": "rotational_symmetric",
                "domain": {
                    "r_min_m": 0.0,
                    "r_max_m": args.domain_radius_m,
                    "z_min_m": 0.0,
                    "z_max_m": args.length_m,
                },
                "embedded_electrodes": embedded,
            },
            "boundaries": boundaries,
            "outputs": [{
                "id": "runtime",
                "kind": "cartesian_field_array",
                "path": str((out_dir / f"{stem}.h5").resolve()),
                "grid": {
                    "x_m": linspace_count(-args.trajectory_radius_m, args.trajectory_radius_m, args.xy_nodes),
                    "y_m": linspace_count(-args.trajectory_radius_m, args.trajectory_radius_m, args.xy_nodes),
                    "z_m": linspace_count(0.0, args.length_m, args.z_nodes),
                },
            }],
            "numerics": {
                "tolerance": args.tolerance,
                "max_iterations": args.max_iterations,
                "relaxation": args.relaxation,
                "grid": {"r_nodes": args.r_nodes, "z_nodes": args.solve_z_nodes},
            },
        }
    }


def make_trajectory_config(args: argparse.Namespace, out_dir: Path, fieldsolver_configs: list[Path]) -> dict[str, Any]:
    field_terms = []
    for phase_index in range(args.phases):
        phase = -2.0 * math.pi * phase_index / float(args.phases)
        # The phase maps are spatial basis fields for the repeated ring array;
        # no alternate runtime field path is introduced here.
        field_terms.append({
            "file": str((out_dir / f"twims{args.rings:02d}_phase{phase_index:02d}.h5").resolve()),
            "scale_type": "TWIMS",
            "twims_amplitude_V": args.twims_amplitude_V,
            "twims_offset_V": args.twims_offset_V,
            "twims_frequency_Hz": args.twims_frequency_Hz,
            "twims_wavelength_m": args.twims_wavelength_m,
            "twims_electrode_position_m": 0.0,
            "twims_phase_rad": phase,
            "twims_waveform": args.twims_waveform,
            "twims_duty_cycle": args.twims_duty_cycle,
        })

    database = (ROOT / "data" / "species_database_v1.json").resolve()
    try:
        species_database = os.path.relpath(database, out_dir)
    except ValueError:
        # Different Windows drive roots have no relative representation.
        species_database = str(database)

    return {
        "title": f"TWIMS {args.rings}-ring FieldSolver preprocessing example",
        "fieldsolver_preprocessing": {
            "solves": [
                {"config": str(path.relative_to(out_dir))}
                for path in fieldsolver_configs
            ]
        },
        "simulation": {
            "total_time_s": args.total_time_s,
            "dt_s": args.dt_s,
            "write_interval": args.write_interval,
            "integrator": "RK4",
            "enable_gpu": False,
            "enable_openmp": True,
            "rng_seed": 42,
        },
        "physics": {
            "collision_model": args.collision_model,
            "collision_multi_event_mode": True,
            "collision_max_events_per_step": args.collision_max_events_per_step,
            "enable_reactions": False,
            "enable_space_charge": False,
        },
        "output": {
            "folder": str(out_dir.resolve()),
            "trajectory_file": "ims_twims_ring_array_preprocessing.h5",
            "print_progress": False,
        },
        "ions": {
            "species": [{
                "id": "H3O+",
                "count": args.ion_count,
                "position": {
                    "type": "gaussian",
                    "center": [0.0, 0.0, args.initial_z_m],
                    "std": [0.0002, 0.0002, 0.0001],
                },
                "velocity": {"type": "thermal", "temperature_K": args.ion_temperature_K},
            }]
        },
        "species_database": species_database,
        "domains": [{
            "name": "twims_ring_array",
            "instrument": "TWIMS",
            "geometry": {
                "origin_m": [0.0, 0.0, 0.0],
                "length_m": args.length_m,
                "radius_m": args.trajectory_radius_m,
            },
            "env": {
                "temperature_K": 300.0,
                "pressure_Pa": args.pressure_Pa,
                "gas_species": "N2",
                "gas_velocity_m_s": [0.0, 0.0, 0.0],
            },
            "fields": {
                "RF": {
                    "voltage_V": args.rf_voltage_V,
                    "frequency_Hz": args.rf_frequency_Hz,
                    "phase_rad": args.rf_phase_rad,
                },
                "DC": {"quad_V": args.dc_quad_V},
                "field_array_terms": field_terms,
            },
        }],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "tmp" / "twims_fieldsolver_40ring")
    parser.add_argument("--rings", type=int, default=40)
    parser.add_argument("--phases", type=int, default=8)
    parser.add_argument("--length-m", type=float, default=0.05)
    parser.add_argument("--trajectory-radius-m", type=float, default=0.004)
    parser.add_argument("--domain-radius-m", type=float, default=0.006)
    parser.add_argument("--ring-r-min-m", type=float, default=0.0044)
    parser.add_argument("--ring-r-max-m", type=float, default=0.0054)
    parser.add_argument("--ring-width-fraction", type=float, default=0.45)
    parser.add_argument("--xy-nodes", type=int, default=81)
    parser.add_argument("--z-nodes", type=int, default=121)
    parser.add_argument("--r-nodes", type=int, default=49)
    parser.add_argument("--solve-z-nodes", type=int, default=321)
    parser.add_argument("--tolerance", type=float, default=1e-7)
    parser.add_argument("--max-iterations", type=int, default=20000)
    parser.add_argument("--relaxation", type=float, default=1.7)
    parser.add_argument("--twims-amplitude-V", type=float, default=10.0)
    parser.add_argument("--twims-offset-V", type=float, default=2.0)
    parser.add_argument("--twims-frequency-Hz", type=float, default=30000.0)
    parser.add_argument(
        "--twims-wavelength-m",
        type=float,
        default=None,
        help="Travelling-wave wavelength; defaults to phases * ring pitch",
    )
    parser.add_argument("--twims-waveform", choices=("sinusoidal", "asymmetric_square"), default="asymmetric_square")
    parser.add_argument("--twims-duty-cycle", type=float, default=0.25)
    parser.add_argument("--rf-voltage-V", type=float, default=180.0)
    parser.add_argument("--rf-frequency-Hz", type=float, default=2.0e6)
    parser.add_argument("--rf-phase-rad", type=float, default=0.0)
    parser.add_argument("--dc-quad-V", type=float, default=0.0)
    parser.add_argument("--total-time-s", type=float, default=5e-3)
    parser.add_argument("--dt-s", type=float, default=2e-8)
    parser.add_argument("--write-interval", type=int, default=250)
    parser.add_argument("--ion-count", type=int, default=50)
    parser.add_argument("--ion-temperature-K", type=float, default=1.0)
    parser.add_argument("--initial-z-m", type=float, default=0.005)
    parser.add_argument("--pressure-Pa", type=float, default=300.0)
    parser.add_argument("--collision-model", choices=("NoCollisions", "HSS", "EHSS"), default="HSS")
    parser.add_argument("--collision-max-events-per-step", type=int, default=4)
    args = parser.parse_args()

    if args.rings <= 0 or args.phases <= 0:
        raise SystemExit("--rings and --phases must be positive")
    if args.ring_r_min_m <= args.trajectory_radius_m:
        raise SystemExit("--ring-r-min-m must be outside the trajectory radius")
    if args.ring_r_max_m >= args.domain_radius_m:
        raise SystemExit("--ring-r-max-m must be inside the solve domain radius")
    # Conductor-intersecting cells invalidate their corner nodes; runtime
    # trilinear interpolation requires all eight corners. Reserve two Cartesian
    # cell diagonals between the transport cylinder and the electrode aperture.
    if args.xy_nodes < 2:
        raise SystemExit("--xy-nodes must be at least 2")
    spacing = 2.0 * args.trajectory_radius_m / (args.xy_nodes - 1)
    if 2.0 * math.sqrt(2.0) * spacing >= args.ring_r_min_m - args.trajectory_radius_m:
        raise SystemExit("--xy-nodes too coarse for electrode-mask clearance around the transport cylinder")
    if args.twims_wavelength_m is None:
        args.twims_wavelength_m = args.length_m * float(args.phases) / float(args.rings)
    if args.twims_wavelength_m <= 0.0:
        raise SystemExit("--twims-wavelength-m must be positive")

    out_dir = args.output_dir if args.output_dir.is_absolute() else ROOT / args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    fieldsolver_configs = []
    for phase_index in range(args.phases):
        config = make_fieldsolver_config(args, phase_index, out_dir)
        path = out_dir / f"twims{args.rings:02d}_phase{phase_index:02d}.json"
        path.write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
        fieldsolver_configs.append(path)

    trajectory = make_trajectory_config(args, out_dir, fieldsolver_configs)
    trajectory_path = out_dir / f"ims_twims_{args.rings:02d}ring_preprocessing.json"
    trajectory_path.write_text(json.dumps(trajectory, indent=2) + "\n", encoding="utf-8")
    print(trajectory_path.resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
