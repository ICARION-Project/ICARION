# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Crossing interpolation and exclusion rules of the scientific example."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
from examples.fieldsolver.einzel_lens.analyze import Beam, crossings, verify_initial_ensemble


def beam(z, x=None, death=-1.0):
    z = np.asarray(z, dtype=float)
    if z.ndim == 1:
        z = z[:, None]
    p = np.zeros((*z.shape, 3))
    p[:, :, 2] = z
    if x is not None:
        p[:, :, 0] = np.asarray(x)[:, None]
    v = np.zeros_like(p)
    v[:, :, 2] = 1.0
    n = z.shape[1]
    return Beam(np.arange(len(z), dtype=float), p, v, p[0].copy(), v[0].copy(),
                np.full(n, death), np.ones(n), np.ones(n), np.full(n, "test"))


def test_crossing_interpolates_position_time_and_velocity():
    b = beam([0, 2], [0, 4])
    b.velocities[1, 0, 0] = 8
    ids, p, v, t = crossings(b, .5)
    np.testing.assert_array_equal(ids, [0])
    np.testing.assert_allclose(p, [[1, 0, .5]])
    np.testing.assert_allclose(v, [[2, 0, 1]])
    np.testing.assert_allclose(t, [.25])


def test_only_first_forward_crossing_and_no_nonarrivals():
    b = beam([[0, 0, 2], [2, .2, 0], [0, .3, -.1], [2, .4, -.2]])
    ids, _, _, t = crossings(b, 1)
    np.testing.assert_array_equal(ids, [0])
    np.testing.assert_allclose(t, [.5])


def test_endpoint_on_plane_counted_once():
    ids, _, _, t = crossings(beam([0, 1, 1, 2]), 1)
    np.testing.assert_array_equal(ids, [0])
    np.testing.assert_allclose(t, [1])


def test_dead_endpoints_and_missing_crossings_are_excluded():
    assert len(crossings(beam([0, 2], death=.75), 1)[0]) == 0
    ids, p, v, t = crossings(beam([0, .2]), 1)
    assert len(ids) == 0 and p.shape == v.shape == (0, 3) and t.shape == (0,)


def test_ensemble_check_uses_arrays_not_seed():
    a, b = beam([0, 2]), beam([0, 2])
    verify_initial_ensemble(a, b)
    b.initial_velocities[0, 0] = 1e-12
    with pytest.raises(ValueError, match="Initial ensembles differ"):
        verify_initial_ensemble(a, b)
