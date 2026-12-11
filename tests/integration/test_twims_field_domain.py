# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Generated TWIMS masks must cover interpolation cells in the transport cylinder."""

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", type=Path, required=True)
    parser.add_argument("--fieldsolver", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="icarion twims field ") as directory:
        output = Path(directory) / "generated"
        subprocess.run([sys.executable, str(args.repo_root / "tools/generate_twims_ring_array_example.py"),
                        "--output-dir", str(output), "--phases", "1"], check=True)
        config = output / "twims40_phase00.json"
        subprocess.run([str(args.fieldsolver), "--config", str(config)], check=True)
        solve = json.loads(config.read_text())["fieldsolver"]
        with h5py.File(solve["outputs"][0]["path"], "r") as handle:
            x, y = handle["x"][:], handle["y"][:]
            mask = handle["valid_mask"][:].astype(bool)
        # Check all eight corners of every exported cell touching the cylinder,
        # including the two invalid corners at the original crash position.
        def min_abs(axis):
            return np.where((axis[:-1] <= 0) & (axis[1:] >= 0), 0.,
                            np.minimum(np.abs(axis[:-1]), np.abs(axis[1:])))
        touches = np.hypot(min_abs(x)[:, None], min_abs(y)[None, :]) <= .004
        valid = np.ones((len(x) - 1, len(y) - 1, mask.shape[2] - 1), dtype=bool)
        for i in (0, 1):
            for j in (0, 1):
                for k in (0, 1):
                    valid &= mask[i:i + valid.shape[0], j:j + valid.shape[1], k:k + valid.shape[2]]
        assert valid[touches].all(), "Conductor clearance invalidates transport interpolation cells"
        # InvalidMask safety still exists outside the transport cylinder.
        assert not mask.all(), "Electrode masks unexpectedly disabled"


if __name__ == "__main__":
    main()
