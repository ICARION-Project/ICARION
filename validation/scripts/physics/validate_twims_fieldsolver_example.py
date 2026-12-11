#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Smoke-validate the TWIMS example that uses FieldSolver-generated field arrays."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from time import time_ns

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fieldsolver"))
from artifact_contract import strict_json, validate_artifact

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTPUT_DIR = Path(os.environ.get("ICARION_VALIDATION_RUN_DIR", ROOT / "validation/runs" / f"twims-{time_ns()}")) / "twims_fieldsolver"


def validate_cartesian_phase_map(path):
    """Require finite physical samples and preserve the conductor-mask contract."""
    with h5py.File(path, "r") as handle:
        mask = np.asarray(handle["valid_mask"])
        ez = np.asarray(handle["Ez"], dtype=float)
        if mask.shape != ez.shape or not np.isin(mask, [0, 1]).all() or not np.any(mask == 1):
            raise ValueError(f"Malformed or empty TWIMS validity mask: {path}")
        valid = mask == 1
        for component in ("Ex", "Ey", "Ez", "phi"):
            values = np.asarray(handle[component], dtype=float)
            if (values.shape != mask.shape or not np.isfinite(values[valid]).all()
                    or not np.isnan(values[~valid]).all()):
                raise ValueError(f"TWIMS field violates validity-mask contract: {path}: {component}")
        if not np.any(np.abs(ez[valid]) > 0.):
            raise ValueError(f"Generated TWIMS field has no nonzero valid Ez: {path}")


def validate_phase_map(path, artifact_validator=None):
    with h5py.File(path, "r") as handle:
        native = handle.attrs.get("icarion_artifact_type") in (
            "rotational_symmetric_field", b"rotational_symmetric_field")
    if not native:
        # Preserve the original Cartesian branch and its acceptance behavior.
        return validate_cartesian_phase_map(path)
    if artifact_validator is None:
        raise ValueError("Native RZ validation requires the authoritative reader CLI")
    result = validate_artifact(path, "ring_rz", artifact_validator)
    with h5py.File(path, "r") as handle:
        valid = handle["valid_mask"][:] == 1
        if not np.any(np.abs(handle["Ez"][:][valid]) > 0.):
            raise ValueError(f"Generated TWIMS field has no nonzero valid Ez: {path}")
    return result


def validate_phase_maps(paths, artifact_validator=None, phase_configs=None):
    if len(paths) != 8 or len({Path(p).resolve() for p in paths}) != 8:
        raise ValueError("TWIMS requires eight distinct phase paths")
    if phase_configs is not None and len(phase_configs) != 8:
        raise ValueError("Missing phase configuration identities")
    receipts = []
    geometry = None
    identities = set()
    for phase, path in enumerate(paths):
        receipt = validate_phase_map(path, artifact_validator)
        if receipt is not None:
            if phase_configs is None:
                raise ValueError("Native phases require their expected solve configurations")
            expected = strict_json(Path(phase_configs[phase]).read_text())["fieldsolver"]
            with h5py.File(path, "r") as handle:
                actual = strict_json(bytes(handle["fieldsolver_provenance/resolved_config"][:]))["fieldsolver"]
            if any(actual.get(key) != expected.get(key)
                   for key in ("backend", "geometry", "boundaries", "numerics")):
                raise ValueError("Phase provenance differs from its expected solve configuration")
            receipt["phase"] = phase
            receipt["solve_config_sha256"] = hashlib.sha256(Path(phase_configs[phase]).read_bytes()).hexdigest()
            if receipt["sha256"] in identities:
                raise ValueError("Duplicate native phase artifact identity")
            identities.add(receipt["sha256"])
            if geometry is not None and geometry != receipt["geometry_identity"]:
                raise ValueError("Incompatible phase geometry identities")
            geometry = receipt["geometry_identity"]
        receipts.append(receipt)
    if any(r is None for r in receipts) and not all(r is None for r in receipts):
        raise ValueError("Mixed native/Cartesian phase contracts")
    return receipts


def validate_workflow_config(config_json):
    simulation = config_json["simulation"]
    if simulation["total_time_s"] < 5e-3 or simulation["dt_s"] > 2e-8:
        raise RuntimeError("Generated TWIMS example is not using the expected 5 ms RF-resolved run settings")
    if config_json["ions"]["species"][0]["count"] < 50:
        raise RuntimeError("Generated TWIMS example should track at least 50 ions")
    fields = config_json["domains"][0]["fields"]
    if "RF" not in fields or fields["RF"].get("voltage_V", 0.0) <= 0.0:
        raise RuntimeError("Generated TWIMS example is missing RF confinement")
    env = config_json["domains"][0]["env"]
    if env.get("pressure_Pa", 0.0) < 100.0 or config_json["physics"].get("collision_model") == "NoCollisions":
        raise RuntimeError("Generated TWIMS example should use collisional IMS/TWIMS smoke settings")



def validate_output_scope(config_path: Path, output_dir: Path, expected_phases: int):
    """Validate every write target before launching an explicit configuration."""
    config = json.loads(config_path.read_text())
    root = output_dir.resolve()
    def contained(value, base=ROOT):
        path = (base / value).resolve()
        if not path.is_relative_to(root) or path == root:
            raise ValueError(f"Write target escapes fresh TWIMS output: {path}")
        return path
    folder = (ROOT / config["output"]["folder"]).resolve()
    if folder != root:
        raise ValueError("TWIMS output.folder must equal the requested fresh directory")
    contained(config["output"]["trajectory_file"], folder)
    preprocessing = config.get("fieldsolver_preprocessing", {})
    if set(preprocessing) != {"solves"}:
        raise ValueError("Only the audited solves-only TWIMS preprocessing is supported")
    solves = preprocessing["solves"]
    if len(solves) != expected_phases or not solves:
        raise ValueError("Missing mandatory TWIMS phase configuration")
    paths = []
    for solve in solves:
        if set(solve) != {"config"}:
            raise ValueError("Unreviewed preprocessing overrides")
        path = (config_path.parent / solve["config"]).resolve()
        if path in paths:
            raise ValueError("Duplicate TWIMS phase configuration")
        paths.append(path)
        document = json.loads(path.read_text())
        if set(document) != {"fieldsolver"}:
            raise ValueError("Nested/unreviewed FieldSolver preprocessing")
        fields = document["fieldsolver"]
        base = path.parent if fields.get("path_base") == "config" else ROOT
        if not fields.get("outputs"):
            raise ValueError("Missing mandatory phase output")
        for target in fields["outputs"]:
            contained(target["path"], base)
    return config, paths


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=None)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--rings", type=int, default=40)
    parser.add_argument("--phases", type=int, default=8)
    parser.add_argument("--icarion", type=Path, default=Path(os.environ.get("ICARION_BIN", str(ROOT / "build" / "src" / "icarion_main"))))
    parser.add_argument("--artifact-validator", type=Path,
                        default=None, help="Read-only field_artifact_validate executable")
    args = parser.parse_args()

    binary = args.icarion if args.icarion.is_absolute() else ROOT / args.icarion
    if not binary.is_file() or not os.access(binary, os.X_OK):
        raise SystemExit(f"Missing icarion_main binary: {binary}")

    output_dir = args.output_dir if args.output_dir.is_absolute() else ROOT / args.output_dir
    if output_dir.exists():
        raise SystemExit(f"Output directory already exists: {output_dir}")
    if args.config is None:
        generated = subprocess.check_output(
            [
                sys.executable,
                str(ROOT / "tools" / "generate_twims_ring_array_example.py"),
                "--output-dir",
                str(output_dir),
                "--rings",
                str(args.rings),
                "--phases",
                str(args.phases),
            ],
            cwd=ROOT,
            text=True,
        ).strip()
        config = ROOT / generated
    else:
        config = args.config if args.config.is_absolute() else ROOT / args.config

    config_json, phase_configs = validate_output_scope(config, output_dir, args.phases)
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest = {"binary": str(binary.resolve()), "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
                "configurations": {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in [config, *phase_configs]},
                "expected_trajectory_cases": 1, "expected_phase_maps": args.phases}
    with (output_dir / "manifest.json").open("x") as handle:
        json.dump(manifest, handle, indent=2)
    stage = dict(expected=1, attempted=0, executed=0, valid_output=0, analyzed=0,
                 physically_validated=0, failed=1, skipped=0, missing=1,
                 physical_status="PHYSICAL_VALIDATION_NOT_ESTABLISHED")
    summary_path = output_dir / 'summary.json'
    def save_stage():
        summary_path.write_text(json.dumps(stage, indent=2))
    save_stage()
    subprocess.run([sys.executable, str(ROOT / "schema" / "validator.py"), str(config)], cwd=ROOT, check=True)
    stage.update(attempted=1, missing=0)
    save_stage()
    result = subprocess.run([str(binary), str(config)], cwd=ROOT, capture_output=True, text=True)
    (output_dir / "simulation.stdout").write_text(result.stdout)
    (output_dir / "simulation.stderr").write_text(result.stderr)
    (output_dir / "simulation.exitcode").write_text(str(result.returncode))
    stage['executed'] = int(result.returncode == 0)
    save_stage()
    result.check_returncode()

    config_json = json.loads(config.read_text(encoding="utf-8"))
    validate_workflow_config(config_json)

    field_paths = [
        output_dir / f"twims{args.rings:02d}_phase{phase:02d}.h5"
        for phase in range(args.phases)
    ]
    output_path = output_dir / config_json["output"]["trajectory_file"]
    missing = [path for path in field_paths if not path.exists()]
    if missing:
        raise RuntimeError(f"FieldSolver preprocessing did not create all TWIMS maps: {missing}")
    if not output_path.exists():
        raise RuntimeError(f"TWIMS simulation did not create {output_path}")

    phase_receipts = validate_phase_maps(field_paths, args.artifact_validator, phase_configs)
    with (output_dir / "phase-validation.json").open("x") as stream:
        json.dump(phase_receipts, stream, indent=2)

    with h5py.File(output_path, "r") as handle:
        if "trajectory" not in handle and "analysis" not in handle:
            raise RuntimeError("TWIMS output HDF5 has neither trajectory nor analysis group")
        stage['valid_output'] = 1
        save_stage()
        active_ions = int(handle["metadata/completion/active_ions"][()])
        ion_count = int(config_json["ions"]["species"][0]["count"])
        positions = np.array(handle["trajectory/positions"], dtype=float)
        valid = np.isfinite(positions).all(axis=2)
        final_z = []
        for ion_index in range(positions.shape[1]):
            frames = np.flatnonzero(valid[:, ion_index])
            if frames.size:
                final_z.append(float(positions[frames[-1], ion_index, 2]))
        median_final_z = float(np.median(final_z)) if final_z else 0.0
        domain_length_m = float(config_json["domains"][0]["geometry"]["length_m"])
        enough_active = active_ions >= max(1, int(0.8 * ion_count))
        transported_to_exit = median_final_z >= 0.75 * domain_length_m
        if not (enough_active or transported_to_exit):
            raise RuntimeError(
                "TWIMS smoke neither retained ions nor transported them near the exit: "
                f"active={active_ions}, median_final_z={median_final_z:.6g} m"
            )

    stage.update(analyzed=1, failed=0)
    save_stage()
    print(
        f"PASS twims_fieldsolver_example rings={args.rings} phases={args.phases} "
        f"maps={len(field_paths)} active={active_ions} median_final_z={median_final_z:.6g} "
        f"output={output_path}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
