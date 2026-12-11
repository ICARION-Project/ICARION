# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Shared display-aspect selection for two-dimensional analysis plots."""

from __future__ import annotations

from typing import Any

import numpy as np

ADAPTIVE_ASPECT_RATIO_LIMIT = 4.0


def choose_plot_aspect(
    horizontal_axis: np.ndarray,
    vertical_axis: np.ndarray,
    requested: str,
) -> tuple[str, float]:
    """Choose a readable aspect while retaining an explicit equal-scale mode."""
    if requested not in {"adaptive", "equal", "auto"}:
        raise ValueError(f"unsupported plot aspect {requested!r}")
    horizontal_span = float(np.ptp(horizontal_axis))
    vertical_span = float(np.ptp(vertical_axis))
    smaller_span = min(horizontal_span, vertical_span)
    if smaller_span <= 0.0:
        raise ValueError("plot axes must each span a positive physical distance")
    span_ratio = max(horizontal_span, vertical_span) / smaller_span
    if requested == "adaptive":
        aspect = "auto" if span_ratio > ADAPTIVE_ASPECT_RATIO_LIMIT else "equal"
    else:
        aspect = requested
    return aspect, span_ratio


def apply_plot_aspect(
    axes: Any,
    horizontal_axis: np.ndarray,
    vertical_axis: np.ndarray,
    requested: str,
) -> None:
    """Apply and report the selected display aspect on Matplotlib axes."""
    aspect, span_ratio = choose_plot_aspect(
        horizontal_axis,
        vertical_axis,
        requested,
    )
    axes.set_aspect(aspect, adjustable="box")
    print(f"display aspect={aspect}; physical span ratio={span_ratio:.6g}")
