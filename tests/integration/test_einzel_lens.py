# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Run the actual Einzel-lens example without prescribing a focusing outcome."""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from examples.fieldsolver.einzel_lens.analyze import analyze, crossings, load_beam
from examples.fieldsolver.einzel_lens.run_study import prepare_pair, run_pair


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--icarion", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="icarion einzel lens ") as temp:
        project = Path(temp) / "example with spaces"
        prepare_pair(project, "baseline", ions=16)
        run_pair(project, args.icarion)
        report = analyze(project)
        assert report["identical_initial_ensemble"]
        assert report["reference_max_abs_field_V_per_m"] == 0.0
        assert report["reference_max_abs_phi_V"] == 0.0
        reference = load_beam(project / "reference/trajectories.h5")
        ids, p, v, times = crossings(reference, .028)
        assert len(ids) == 16
        # Exact collision-free, zero-field ballistic solution (SI units).
        expected_t = (.028 - reference.initial_positions[:, 2]) / reference.initial_velocities[:, 2]
        expected_p = reference.initial_positions + expected_t[:, None] * reference.initial_velocities
        np.testing.assert_allclose(times, expected_t, rtol=1e-11, atol=1e-18)
        np.testing.assert_allclose(p, expected_p, rtol=1e-10, atol=1e-13)
        np.testing.assert_array_equal(v, reference.initial_velocities)
        for name in ("reference", "lens"):
            m = report[name]
            assert m["injected"] == 16 and m["crossing"] == 16
            assert 0 < m["r50_m"] <= m["r90_m"] <= m["r95_m"] < .003
            assert 0 <= m["acceptance_target_over_injected"] <= 1
            # Gross-consistency bound: <0.1% of injection energy, not a focus gate.
            assert m["max_abs_delta_K_plus_q_phi_eV"] < .15
            with h5py.File(project / name / "field.h5") as h:
                assert np.all(h["valid_mask"][:] == 1)
                for key in ("phi", "Ex", "Ey", "Ez"):
                    assert np.isfinite(h[key][:]).all()
                assert np.min(h["phi"][:]) >= -1e-7
                assert np.max(h["phi"][:]) <= 100 + 1e-7
        assert report["lens"]["mean_kinetic_at_center_eV"] < report["lens"]["mean_initial_kinetic_eV"]
        assert report["lens"]["mean_kinetic_eV"] > report["lens"]["mean_kinetic_at_center_eV"]
        with h5py.File(project / "reference/field.h5") as a, h5py.File(project / "lens/field.h5") as b:
            np.testing.assert_array_equal(a["fieldsolver_provenance/geometry"][:],
                                          b["fieldsolver_provenance/geometry"][:])
        for stem in ("01_potential", "02_trajectories", "03_focusing"):
            for suffix in ("png", "pdf"):
                assert (project / "figures" / f"{stem}.{suffix}").stat().st_size > 1000
        json.dumps(report, allow_nan=False)
    print("Einzel lens: preprocessing, identical ensemble, ballistic reference, energy and figures PASS")


if __name__ == "__main__":
    main()
