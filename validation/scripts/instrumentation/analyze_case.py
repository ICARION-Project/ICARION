# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Per-case adapter for the existing instrument analyzers (no new references)."""

import argparse
import importlib.util
import json
import math
import sys
from pathlib import Path

import h5py
import numpy as np

SCRIPTS = {
    "ims": "ims/analyze_ims_drift.py",
    "fticr": "fticr/analyze_fticr_frequencies.py",
    "lqit": "lqit/analyze_lqit_stability.py",
    "orbitrap": "orbitrap/analyze_orbitrap_frequency.py",
    "tof": "tof/analyze_tof_flight_time.py",
    "quadrupole": "quadrupole/analyze_quad_stability.py",
}


def check_output(path):
    with h5py.File(path, "r") as handle:
        times = handle["trajectory/time"][:]
        positions = handle["trajectory/positions"]
        if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
                or not (np.diff(times) > 0).all() or positions.ndim != 3
                or positions.shape != (len(times), positions.shape[1], 3)
                or positions.shape[1] == 0):
            raise ValueError("Malformed or empty trajectory")
        for frame in positions:
            if not np.isfinite(frame).all():
                raise ValueError("Nonfinite trajectory positions")


def finite_json(value):
    if isinstance(value, dict):
        return {key: finite_json(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [finite_json(item) for item in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        raise ValueError("Nonfinite analysis observable")
    return value


def analyze(instrument, path, config_path):
    script = Path(__file__).parent / SCRIPTS[instrument]
    sys.path.insert(0, str(script.parent))
    spec = importlib.util.spec_from_file_location("instrument_analysis_" + instrument, script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    config = json.loads(config_path.read_text())
    physical = "PHYSICAL_VALIDATION_NOT_ESTABLISHED"
    if instrument == "ims":
        metrics = module.analyze_drift(path)
    elif instrument == "lqit":
        metrics = module.analyze_lqit_stability(path)
    elif instrument == "orbitrap":
        metrics = module.analyze_trajectory(path, config_path=config_path)
    elif instrument == "tof":
        metrics = module.analyze_tof_trajectory(path, config_path=config_path)
        # Infinite resolving power for identical arrivals is not a required
        # flight-time observable; retain it as an explicitly unavailable diagnostic.
        for item in metrics:
            if not np.isfinite(item["resolution"]):
                item["resolution"] = None
    elif instrument == "quadrupole":
        a, q, *_ = module.read_config_parameters(config_path)
        transmission, initial, final = module.analyze_trajectory(path)
        agreement = bool(module.in_first_stability_region(a, q)) == bool(
            transmission >= module.EMPIRICAL_STABILITY_THRESHOLD)
        metrics = dict(a=a, q=q, transmission=transmission, initial=initial, final=final,
                       agreement=agreement)
        physical = "PHYSICAL_VALIDATION_PASS" if agreement else "PHYSICAL_VALIDATION_FAIL"
    else:
        fields = config["domains"][0]["fields"]
        magnetic = fields.get("B", fields.get("magnetic", {}))
        strength = np.linalg.norm(magnetic["field_strength_T"])
        metrics = []
        for species in config["ions"]["species"]:
            name = species.get("id", species.get("species_id"))
            reference = module.Q_E * strength / (2 * np.pi * module.SPECIES_MASSES[name] * module.AMU_TO_KG)
            frequency, radius, period, *_ = module.measure_cyclotron_frequency(
                path, species_id=name, expected_freq=reference)
            metrics.append(dict(species=name, frequency=frequency, reference=reference,
                                radius=radius, period=period, error_pct=100 * (frequency-reference)/reference))
    if metrics is None or metrics == []:
        raise ValueError("Analyzer produced no required observables")
    if instrument in ("orbitrap", "tof"):
        expected = {s.get("id", s.get("species_id")) for s in config["ions"]["species"]}
        if {row["species"] for row in metrics} != expected:
            raise ValueError("Analyzer omitted a required species")
    return finite_json(metrics), physical


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instrument", choices=SCRIPTS)
    parser.add_argument("config", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    report = {"valid_output": False, "analyzed": False,
              "physical_status": "PHYSICAL_VALIDATION_NOT_ESTABLISHED"}
    try:
        config = json.loads(args.config.read_text())
        path = Path(config["output"]["folder"]) / config["output"]["trajectory_file"]
        check_output(path)
        report["valid_output"] = True
        report["metrics"], report["physical_status"] = analyze(args.instrument, path, args.config)
        report["analyzed"] = True
    except Exception as exc:
        report["error"] = str(exc)
    with args.report.open("x") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
    return 0 if report["analyzed"] and report["physical_status"] != "PHYSICAL_VALIDATION_FAIL" else 1


if __name__ == "__main__":
    raise SystemExit(main())
