# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Shared FieldSolver v1.2 validation policy and result evaluation."""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Iterable

PASS = "PASS"
FAIL = "FAIL"
DIAG = "DIAG"


@dataclass(frozen=True)
class MetricLimit:
    metric: str
    limit: float
    comparator: str = "max"


@dataclass(frozen=True)
class ThresholdPolicy:
    """Release-gate thresholds for FieldSolver v1.2 validation.

    Plate limits preserve the existing smoke requirement of 1e-6 on potential
    and each electric-field component. Annular and backend limits were selected
    from the current solver smoke preset on 2026-07-13 with roughly 2x-10x
    margin over observed discretization error. A zero-field annular solution has
    O(1) relative RMS error for phi/Ex and cannot pass these limits.
    """

    plate: tuple[MetricLimit, ...] = (
        MetricLimit("phi_max_abs", 1e-6),
        MetricLimit("ex_max_abs", 1e-6),
        MetricLimit("ey_max_abs", 1e-6),
        MetricLimit("ez_max_abs", 1e-6),
    )
    annular_fd: tuple[MetricLimit, ...] = (
        MetricLimit("phi_rel_rms", 1e-3),
        MetricLimit("Ex_rel_rms", 1e-3),
        MetricLimit("Ez_rms", 1e-3),
    )
    annular_rot_fem: tuple[MetricLimit, ...] = (
        MetricLimit("phi_rel_rms", 1e-3),
        MetricLimit("Ex_rel_rms", 5e-2),
        MetricLimit("Ez_rms", 2e-2),
    )
    backend_compare: tuple[MetricLimit, ...] = (
        MetricLimit("phi_rel_rms", 5e-4),
        MetricLimit("Ex_rel_rms", 3e-2),
        MetricLimit("Ez_rms", 5e-3),
        MetricLimit("Ey_max_abs", 5e-7),
    )
    convergence_primary_metrics: tuple[str, ...] = ("phi_rel_rms", "Ex_rel_rms")
    convergence_base_regression_factor: float = 1.05

    def scaled(self, factor: float) -> "ThresholdPolicy":
        if factor <= 0.0:
            raise ValueError("threshold scale must be positive")

        def scale_limits(limits: tuple[MetricLimit, ...]) -> tuple[MetricLimit, ...]:
            return tuple(replace(limit, limit=limit.limit * factor) for limit in limits)

        return replace(
            self,
            plate=scale_limits(self.plate),
            annular_fd=scale_limits(self.annular_fd),
            annular_rot_fem=scale_limits(self.annular_rot_fem),
            backend_compare=scale_limits(self.backend_compare),
        )


RELEASE_GATE_POLICY = ThresholdPolicy()


@dataclass(frozen=True)
class RunResult:
    case: str
    output: Path
    seconds: float
    metrics: dict[str, float]
    status: str
    reason: str = ""
    limits: dict[str, float] | None = None
    artifacts: dict[str, str | None] | None = None

    @property
    def gated(self) -> bool:
        return self.status in (PASS, FAIL)


def failure_result(case: str, output: Path, seconds: float, reason: str) -> RunResult:
    return RunResult(case=case, output=output, seconds=seconds, metrics={}, status=FAIL, reason=reason)


def diagnostic_result(case: str, output: Path, seconds: float, metrics: dict[str, float], reason: str = "") -> RunResult:
    return RunResult(case=case, output=output, seconds=seconds, metrics=metrics, status=DIAG, reason=reason)


def evaluate_limits(case: str, output: Path, seconds: float, metrics: dict[str, float], limits: Iterable[MetricLimit]) -> RunResult:
    failures: list[str] = []
    limit_map = {item.metric: item.limit for item in limits}
    comparator_map = {item.metric: item.comparator for item in limits}
    for metric, limit in limit_map.items():
        comparator = comparator_map.get(metric, "max")
        if not math.isfinite(limit):
            failures.append(f"{case}: non-finite limit for {metric}: {limit}")
            continue
        if comparator not in ("max", "min", "equal"):
            failures.append(f"{case}: unsupported comparator for {metric}: {comparator}")
            continue
        observed = metrics.get(metric)
        if observed is None:
            failures.append(f"{case}: missing metric {metric} required by limit {limit:.3e}")
        elif not math.isfinite(observed):
            failures.append(f"{case}: {metric} is non-finite ({observed})")
        elif comparator == "max" and observed > limit:
            failures.append(f"{case}: {metric}={observed:.3e} exceeds limit {limit:.3e}")
        elif comparator == "min" and observed < limit:
            failures.append(f"{case}: {metric}={observed:.3e} is below minimum {limit:.3e}")
        elif comparator == "equal" and observed != limit:
            failures.append(f"{case}: {metric}={observed:.3e} does not equal required value {limit:.3e}")
    for metric, observed in metrics.items():
        if metric not in limit_map and not math.isfinite(observed):
            failures.append(f"{case}: {metric} is non-finite ({observed})")
    status = FAIL if failures else PASS
    return RunResult(
        case=case,
        output=output,
        seconds=seconds,
        metrics=metrics,
        status=status,
        reason="; ".join(failures),
        limits=limit_map,
    )


def annular_limits_for_case(case: str, policy: ThresholdPolicy) -> tuple[MetricLimit, ...]:
    if "_rot_fem" in case or case.endswith("rot_fem"):
        return policy.annular_rot_fem
    return policy.annular_fd


def evaluate_convergence(backend_key: str, level_results: dict[str, RunResult], policy: ThresholdPolicy) -> RunResult:
    case = f"convergence_trend_{backend_key}"
    output = level_results["fine"].output
    metrics: dict[str, float] = {}
    failures: list[str] = []

    for metric in policy.convergence_primary_metrics:
        coarse = level_results["coarse"].metrics.get(metric)
        base = level_results["base"].metrics.get(metric)
        fine = level_results["fine"].metrics.get(metric)
        if coarse is None or base is None or fine is None:
            failures.append(f"{case}: missing {metric} on one or more levels")
            continue
        metrics[f"{metric}_coarse"] = coarse
        metrics[f"{metric}_base"] = base
        metrics[f"{metric}_fine"] = fine
        metric_failures = False
        for level_name, observed in (("coarse", coarse), ("base", base), ("fine", fine)):
            if not math.isfinite(observed):
                failures.append(f"{case}: {metric} {level_name} is non-finite ({observed})")
                metric_failures = True
        if metric_failures:
            continue
        if fine >= coarse:
            failures.append(f"{case}: {metric} fine={fine:.3e} is not lower than coarse={coarse:.3e}")
        base_limit = coarse * policy.convergence_base_regression_factor
        if base > base_limit:
            failures.append(f"{case}: {metric} base={base:.3e} exceeds coarse regression limit {base_limit:.3e}")

    limits = {
        f"{metric}_base_regression_factor": policy.convergence_base_regression_factor
        for metric in policy.convergence_primary_metrics
    }
    return RunResult(
        case=case,
        output=output,
        seconds=0.0,
        metrics=metrics,
        status=FAIL if failures else PASS,
        reason="; ".join(failures),
        limits=limits,
    )


def final_status(results: Iterable[RunResult]) -> tuple[int, str]:
    result_list = list(results)
    gated = [result for result in result_list if result.gated]
    failed = [result for result in gated if result.status == FAIL]
    diagnostics = [result for result in result_list if result.status == DIAG]
    if not gated:
        return 1, "FieldSolver validation: FAIL (no gated checks were executed)"
    if failed:
        return 1, f"FieldSolver validation: FAIL ({len(failed)} of {len(gated)} gated checks failed)"
    return 0, f"FieldSolver validation: PASS ({len(gated)} gated checks, {len(diagnostics)} diagnostics)"
