#!/usr/bin/env python3
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    executable = Path(sys.argv[1])
    atom_radius_a = 1.70
    helium_radius_a = 1.40

    with tempfile.TemporaryDirectory(prefix="icarion-ehss-radius-") as tmp:
        tmp_path = Path(tmp)
        geometry = {
            "molecule": {
                "name": "SingleAtom",
                "atoms": [{
                    "element": "C",
                    "pos": [0.0, 0.0, 0.0],
                    "mass_u": 12.0,
                    "partial_charge_e": 1.0,
                    "LJ_sigma_angstrom": 2.0 * atom_radius_a,
                    "LJ_epsilon_eV": 0.0,
                }],
            }
        }
        species = {
            "species": {
                "SingleAtom": {
                    "geometry_file": "SingleAtom.json",
                }
            }
        }
        (tmp_path / "SingleAtom.json").write_text(json.dumps(geometry))
        (tmp_path / "species.json").write_text(json.dumps(species))
        output = tmp_path / "samples.json"

        subprocess.run([
            str(executable),
            "--input", str(tmp_path / "species.json"),
            "--output", str(output),
            "--species", "SingleAtom",
            "--n-orientations", "50",
            "--n-samples", "100000",
            "--seed", "12345",
        ], check=True)

        samples = json.loads(output.read_text())["areas_by_gas_m2"]["He"]
        measured = sum(samples) / len(samples)
        expected = math.pi * ((atom_radius_a + helium_radius_a) * 1e-10) ** 2
        relative_error = abs(measured - expected) / expected
        if relative_error > 0.01:
            raise AssertionError(
                f"single-atom He area {measured:.8e} differs from "
                f"analytic area {expected:.8e} by {relative_error:.2%}"
            )


if __name__ == "__main__":
    main()
