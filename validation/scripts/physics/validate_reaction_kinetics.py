#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Reaction kinetics validation harness.

Runs the agreed scenarios for reaction physics validation:
1. Explicit reversible equilibrium (H3O+ <-> PentanalH+)
2. Thermochemistry-derived dynamic reverse equilibrium
3. First-order unimolecular decay
4. Competing bimolecular channels (He vs Pentanal)
5. Sequential chain (H3O+ -> PentanalH+ -> CaffeineH+)
6. Temperature-dependent Arrhenius sweep

Each scenario points to a dedicated config in validation/configs/physics/reactions.
The script invokes analyze_reactions.py's existing analyzers after all required
outputs are available. Diagnostic analysis does not establish quantitative
physical acceptance.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from analyze_reactions import ANALYZERS, load_species_counts  # noqa: E402

# Physical constants
K_B = 1.380649e-23  # Boltzmann constant [J/K]
E_CHARGE = 1.602176634e-19  # Elementary charge [C]

# Paths
PROJECT_ROOT = Path(__file__).resolve().parents[3]
CONFIG_DIR = PROJECT_ROOT / "validation" / "configs" / "physics" / "reactions"
ICARION_BIN_DEFAULT = Path(os.environ.get("ICARION_BIN", PROJECT_ROOT / "build" / "src" / "icarion_main"))

RUN_DIR = os.environ.get("ICARION_VALIDATION_RUN_DIR")
DEFAULT_RESULTS_ROOT = PROJECT_ROOT / "validation/runs" / ("reactions-" + datetime.now().strftime("%Y%m%d-%H%M%S-%f"))
DEFAULT_LOG_DIR = None
if RUN_DIR:
    RUN_DIR = Path(RUN_DIR)
    DEFAULT_RESULTS_ROOT = RUN_DIR / "results" / "physics" / "reactions"
    DEFAULT_LOG_DIR = RUN_DIR / "logs"



@dataclass
class ScenarioRun:
    """Single configuration within a scenario."""

    label: str
    config_path: Path
    metadata: Dict[str, float] = field(default_factory=dict)


@dataclass
class Scenario:
    """Scenario definition bundling configs and metadata."""

    key: str
    description: str
    runs: List[ScenarioRun]
    metadata: Dict[str, float] = field(default_factory=dict)


SCENARIOS: Dict[str, Scenario] = {
    "equilibrium": Scenario(
        key="equilibrium",
        description="Explicit reversible first-order pair expected to settle at a 75/25 split.",
        runs=[
            ScenarioRun(
                label="equilibrium",
                config_path=CONFIG_DIR / "reversible_equilibrium_h3o_pentanal.json",
                metadata={"k_forward": 1800.0, "k_reverse": 600.0, "n0": 1000.0},
            )
        ],
    ),
    "equilibrium_dynamic": Scenario(
        key="equilibrium_dynamic",
        description="Equilibrium-tagged forward channel with runtime-generated dynamic reverse rate.",
        runs=[
            ScenarioRun(
                label="equilibrium_dynamic",
                config_path=CONFIG_DIR / "reversible_equilibrium_dynamic_h3o_pentanal.json",
                metadata={"k_forward": 1800.0, "k_reverse": 600.0, "n0": 1000.0, "keq": 3.0},
            )
        ],
    ),
    "first_order": Scenario(
        key="first_order",
        description="Single-channel decay to benchmark first-order kinetics (k=5e3 s^-1).",
        runs=[
            ScenarioRun(
                label="first_order_decay",
                config_path=CONFIG_DIR / "first_order_decay_reference.json",
                metadata={"k": 5000.0, "n0": 1000.0},
            )
        ],
    ),
    "competing": Scenario(
        key="competing",
        description="Bimolecular competition between Pentanal and He channels.",
        runs=[
            ScenarioRun(
                label="he_vs_pentanal",
                config_path=CONFIG_DIR / "competing_channels_he_vs_pentanal.json",
                metadata={
                    "k_he": 1.25e-15,
                    "k_pentanal": 3.75e-15,
                    "n_he": 6.760105814970592e22,
                    "n_pentanal": 2.897188206415968e22,
                },
            )
        ],
    ),
    "sequential": Scenario(
        key="sequential",
        description="Two-step sequential chain ending in CaffeineH+.",
        runs=[
            ScenarioRun(
                label="chain",
                config_path=CONFIG_DIR / "sequential_chain_three_species.json",
                metadata={"k1": 1200.0, "k2": 800.0, "n0": 1000.0},
            )
        ],
    ),
    "arrhenius": Scenario(
        key="arrhenius",
        description="Arrhenius sweep for H3O+ -> PentanalH+ across 250/300/350 K.",
        metadata={"prefactor": 2.0e5, "activation_energy_eV": 0.08},
        runs=[
            ScenarioRun(
                label="250K",
                config_path=CONFIG_DIR / "arrhenius_h3o_to_pentanal_250K.json",
                metadata={"temperature_K": 250.0},
            ),
            ScenarioRun(
                label="300K",
                config_path=CONFIG_DIR / "arrhenius_h3o_to_pentanal_300K.json",
                metadata={"temperature_K": 300.0},
            ),
            ScenarioRun(
                label="350K",
                config_path=CONFIG_DIR / "arrhenius_h3o_to_pentanal_350K.json",
                metadata={"temperature_K": 350.0},
            ),
        ],
    ),
}


def log(msg: str, file_handle) -> None:
    """Print to stdout and duplicate into the log file."""

    print(msg)
    file_handle.write(msg + "\n")
    file_handle.flush()


def ensure_config_exists(run: ScenarioRun) -> None:
    if not run.config_path.exists():
        raise FileNotFoundError(f"Missing config: {run.config_path}")


def prepare_config_for_run(config_path: Path, output_folder: Path, snapshot_path: Path) -> Path:
    """Write a per-run snapshot of a config with an overridden output folder."""

    with open(config_path, "r", encoding="utf-8") as handle:
        cfg = json.load(handle)

    # EnumMapper treats None/none/NoCollisions identically; domain indices are
    # assigned from list order by the loader. Preserve originals on disk.
    if cfg["physics"]["collision_model"] == "None":
        cfg["physics"]["collision_model"] = "NoCollisions"
    for index, domain in enumerate(cfg["domains"]):
        if "domain_index" in domain:
            if domain["domain_index"] != index:
                raise ValueError("Legacy domain index differs from runtime list order")
            del domain["domain_index"]

    # Many configs use paths relative to the *config file* location.
    # Once we snapshot the config into the run directory, those relative paths
    # would break unless we rewrite them.
    base_dir = config_path.parent
    for key in ("species_database", "reaction_database"):
        value = cfg.get(key)
        if isinstance(value, str) and value and not Path(value).is_absolute():
            cfg[key] = str((base_dir / value).resolve())

    cfg.setdefault("output", {})["folder"] = str(output_folder)
    snapshot_path.parent.mkdir(parents=True, exist_ok=True)
    with open(snapshot_path, "w", encoding="utf-8") as handle:
        json.dump(cfg, handle, indent=2)
    output_folder.mkdir(parents=True, exist_ok=True)
    return snapshot_path


def run_simulation(config_path: Path, icarion_bin: Path, dry_run: bool, logf) -> bool:
    try:
        rel_path = config_path.relative_to(PROJECT_ROOT)
    except ValueError:
        rel_path = config_path
    cmd = [str(icarion_bin), str(config_path)]
    if dry_run:
        log(f"  [dry-run] {' '.join(cmd)}", logf)
        return True

    log(f"  → Running {rel_path}", logf)
    result = subprocess.run(
        cmd,
        cwd=PROJECT_ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    config_path.with_suffix(".stdout").write_text(result.stdout)
    config_path.with_suffix(".stderr").write_text(result.stderr)
    config_path.with_suffix(".process.json").write_text(json.dumps({
        "command": cmd, "returncode": result.returncode,
        "config_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "binary_sha256": hashlib.sha256(icarion_bin.read_bytes()).hexdigest(),
    }, indent=2) + "\n")
    if result.returncode != 0:
        log("  ✗ Simulation failed", logf)

        stderr = (result.stderr or "").strip()
        stdout = (result.stdout or "").strip()

        def tail_lines(text: str, limit: int = 40) -> str:
            lines = text.splitlines()
            if len(lines) <= limit:
                return text
            return "\n".join(lines[-limit:])

        log(f"    STDERR: {tail_lines(stderr) if stderr else ''}", logf)
        if stdout:
            log("    STDOUT (tail):", logf)
            log(tail_lines(stdout), logf)
        return False

    log("  ✓ Simulation complete", logf)
    return True


def equilibrium_notes(run: ScenarioRun) -> List[str]:
    kf = run.metadata["k_forward"]
    kr = run.metadata["k_reverse"]
    total = run.metadata.get("n0", 1000.0)
    tau = 1.0 / (kf + kr)
    pent_eq = total * kf / (kf + kr)
    h3o_eq = total - pent_eq
    return [
        f"kf={kf:.1f} s^-1, kr={kr:.1f} s^-1",
        f"Time constant tau={(tau * 1e3):.3f} ms",
        f"Equilibrium populations → H3O+={h3o_eq:.1f}, PentanalH+={pent_eq:.1f}",
    ]


def first_order_notes(run: ScenarioRun) -> List[str]:
    k = run.metadata["k"]
    tau = 1.0 / k
    half_life = math.log(2.0) / k
    return [
        f"Decay constant k={k:.1f} s^-1",
        f"Tau={(tau * 1e6):.2f} µs, t1/2={(half_life * 1e6):.2f} µs",
    ]


def competing_notes(run: ScenarioRun) -> List[str]:
    k_he_eff = run.metadata["k_he"] * run.metadata["n_he"]
    k_pent_eff = run.metadata["k_pentanal"] * run.metadata["n_pentanal"]
    total = k_he_eff + k_pent_eff
    branch_pent = k_pent_eff / total
    branch_he = k_he_eff / total
    return [
        f"Effective rates: Pentanal={k_pent_eff:.3e} s^-1, He={k_he_eff:.3e} s^-1",
        f"Expected branching → PentanalH+={branch_pent*100:.1f}%, 2,6-DTBP={branch_he*100:.1f}%",
    ]


def sequential_notes(run: ScenarioRun) -> List[str]:
    k1 = run.metadata["k1"]
    k2 = run.metadata["k2"]
    tau1 = 1.0 / k1
    tau2 = 1.0 / k2
    if k1 != k2:
        t_peak = math.log(k1 / k2) / (k1 - k2)
        peak_str = f"PentanalH+ peak near {t_peak * 1e3:.3f} ms"
    else:
        peak_str = "k1 == k2 → peak undefined"
    return [
        f"k1={k1:.1f} s^-1, tau1={(tau1 * 1e3):.3f} ms",
        f"k2={k2:.1f} s^-1, tau2={(tau2 * 1e3):.3f} ms",
        peak_str,
    ]


def arrhenius_notes(scenario: Scenario) -> List[str]:
    prefactor = scenario.metadata["prefactor"]
    ea_j = scenario.metadata["activation_energy_eV"] * E_CHARGE
    notes = [
        f"Prefactor A={prefactor:.2e} s^-1, Ea={scenario.metadata['activation_energy_eV']:.3f} eV",
        "Predicted rates per temperature:",
    ]
    for run in scenario.runs:
        temp = run.metadata["temperature_K"]
        k_t = prefactor * math.exp(-ea_j / (K_B * temp))
        notes.append(f"  {run.label}: k(T)={k_t:.3e} s^-1, tau={(1.0 / k_t * 1e6):.2f} µs")
    return notes


def scenario_notes(scenario: Scenario) -> Iterable[str]:
    if scenario.key in ("equilibrium", "equilibrium_dynamic"):
        return equilibrium_notes(scenario.runs[0])
    if scenario.key == "first_order":
        return first_order_notes(scenario.runs[0])
    if scenario.key == "competing":
        return competing_notes(scenario.runs[0])
    if scenario.key == "sequential":
        return sequential_notes(scenario.runs[0])
    if scenario.key == "arrhenius":
        return arrhenius_notes(scenario)
    return []


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run ICARION reaction kinetics validation scenarios")
    parser.add_argument(
        "--icarion-bin",
        type=Path,
        default=ICARION_BIN_DEFAULT,
        help="Path to icarion_main (default: build/src/icarion_main)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print what would run without executing simulations",
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_RESULTS_ROOT,
        help="Root folder for reaction outputs (per-scenario subfolders will be created)",
    )
    parser.add_argument(
        "--log-dir",
        type=Path,
        default=DEFAULT_LOG_DIR,
        help="Folder for validation logs",
    )
    parser.add_argument(
        "scenarios",
        nargs="*",
        help=f"Optional subset of scenarios to run (choices: {', '.join(SCENARIOS.keys())}); default: all",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    icarion_bin = args.icarion_bin
    if not icarion_bin.is_absolute():
        icarion_bin = (PROJECT_ROOT / icarion_bin).resolve()
    if not icarion_bin.is_file() or not os.access(icarion_bin, os.X_OK):
        raise SystemExit(f"ICARION executable unavailable: {icarion_bin}")

    output_root = args.output_root
    if not output_root.is_absolute():
        output_root = (PROJECT_ROOT / output_root).resolve()
    output_root.mkdir(parents=True, exist_ok=False)

    log_dir = args.log_dir or output_root / "logs"
    if not log_dir.is_absolute():
        log_dir = (PROJECT_ROOT / log_dir).resolve()
    log_dir.mkdir(parents=True, exist_ok=True)

    log_file = log_dir / "REACTION_KINETICS_VALIDATION.txt"

    requested = [s for s in args.scenarios if s]
    if requested:
        unknown = [s for s in requested if s not in SCENARIOS]
        if unknown:
            raise SystemExit(f"Unknown scenario(s): {', '.join(unknown)}")
        if len(requested) != len(set(requested)):
            raise SystemExit("Duplicate reaction scenario selection")
        scenarios: Iterable[Scenario] = [SCENARIOS[s] for s in requested]
    else:
        scenarios = SCENARIOS.values()

    start = datetime.now().isoformat(timespec="microseconds")

    with open(log_file, "x", encoding="utf-8") as logf:
        log("=" * 80, logf)
        log("REACTION KINETICS VALIDATION", logf)
        log("=" * 80, logf)
        log(f"Project root: {PROJECT_ROOT}", logf)
        log(f"Icarion binary: {icarion_bin}", logf)
        log(f"Dry run: {args.dry_run}", logf)
        log(f"Output root: {output_root}", logf)
        log(f"Log dir: {log_dir}", logf)
        log(f"Start: {start}", logf)
        log("", logf)

        all_ok = True
        rows = []
        analysis_reports = []
        for scenario in scenarios:
            log(f"--- Scenario: {scenario.key} ---", logf)
            log(scenario.description, logf)

            for line in scenario_notes(scenario):
                log(f"  - {line}", logf)

            for run in scenario.runs:
                row = {"scenario": scenario.key, "case": run.label, "attempted": False,
                       "executed": False, "valid_output": False, "analyzed": False}
                rows.append(row)

                # Write per-run config snapshot into the output tree so configs and outputs stay together.
                scenario_out = output_root / scenario.key
                cfg_snapshot = scenario_out / f"{run.config_path.stem}.run_config.json"
                try:
                    ensure_config_exists(run)
                    cfg_to_run = prepare_config_for_run(run.config_path, scenario_out, cfg_snapshot)
                    log(f"\n  → Running {run.config_path}", logf)
                    row["attempted"] = not args.dry_run
                    ok = run_simulation(cfg_to_run, icarion_bin, args.dry_run, logf)
                    row["executed"] = ok and not args.dry_run
                    if not ok:
                        raise RuntimeError("Simulation failed; see retained process logs")
                    if not args.dry_run:
                        config = json.loads(cfg_to_run.read_text())
                        load_species_counts(scenario_out / config["output"]["trajectory_file"])
                        row["valid_output"] = True
                except Exception as exc:
                    row["error"] = str(exc)
                    log(f"EXECUTION_FAIL: {exc}", logf)
                    all_ok = False
            log("", logf)

        # Analysis uses the same selected scenario inventory as execution.
        if all_ok and rows and not args.dry_run:
            for scenario in scenarios:
                try:
                    analysis_reports.append({"scenario": scenario.key,
                                             **asdict(ANALYZERS[scenario.key](output_root))})
                    for row in rows:
                        if row["scenario"] == scenario.key:
                            row["analyzed"] = True
                except Exception as exc:
                    all_ok = False
                    analysis_reports.append({"scenario": scenario.key, "error": str(exc)})
                    log(f"ANALYSIS_FAIL: {scenario.key}: {exc}", logf)

        end = datetime.now().isoformat(timespec="microseconds")
        status = "EXECUTION_NOT_RUN" if args.dry_run else "EXECUTION_PASS" if all_ok else "EXECUTION_FAIL"
        execution_ok = bool(rows) and all(row["executed"] and row["valid_output"] for row in rows)
        status = "EXECUTION_NOT_RUN" if args.dry_run else "EXECUTION_PASS" if execution_ok else "EXECUTION_FAIL"
        analysis_status = ("ANALYSIS_PASS" if rows and all(row["analyzed"] for row in rows)
                           else "ANALYSIS_FAIL" if analysis_reports else "ANALYSIS_NOT_RUN")
        report = {"execution_status": status, "analysis_status": analysis_status,
                  "physical_status": "PHYSICAL_VALIDATION_NOT_ESTABLISHED",
                  "expected": sum(len(s.runs) for s in scenarios),
                  **{key: sum(row[key] for row in rows) for key in ("attempted", "executed", "valid_output", "analyzed")},
                  "physically_validated": 0, "failed": sum(not row["analyzed"] for row in rows) if not args.dry_run else 0,
                  "skipped": len(rows) if args.dry_run else 0, "cases": rows, "analysis": analysis_reports}
        (output_root / "execution_summary.json").write_text(json.dumps(report, indent=2) + "\n")
        log(f"{status}; {analysis_status}; PHYSICAL_VALIDATION_NOT_ESTABLISHED", logf)
        if all_ok:
            log("All requested scenarios finished.", logf)
            log("Analysis is diagnostic; no new physical tolerance is imposed.", logf)
        else:
            log("One or more scenarios failed.", logf)
        log(f"End: {end}", logf)

    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
