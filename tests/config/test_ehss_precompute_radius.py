#!/usr/bin/env python3
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    executable = Path(sys.argv[1])
    ccs_executable = Path(sys.argv[2])
    atom_radii_a = {"H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52}
    gas_radii_a = {"He": 1.40, "Ne": 1.54, "Ar": 1.88, "Kr": 2.02, "Xe": 2.16}

    with tempfile.TemporaryDirectory(prefix="icarion-ehss-radius-") as tmp:
        tmp_path = Path(tmp)
        for element, atom_radius_a in atom_radii_a.items():
            geometry = {
                "molecule": {
                    "name": "SingleAtom",
                    "atoms": [{
                        "element": element,
                        "pos": [0.0, 0.0, 0.0],
                        "mass_u": 12.0,
                        "partial_charge_e": 1.0,
                        "LJ_sigma_angstrom": 9.0,
                        "LJ_epsilon_eV": 0.0,
                    }],
                }
            }
            species = {
                "species": {
                    "SingleAtom": {
                        "geometry_file": "SingleAtom.json",
                        "charge": 1,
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

            data = json.loads(output.read_text())
            if data["parameter_set_id"] != "additive_mantina2009_vdw_v1":
                raise AssertionError("precompute did not record the Mantina parameter set")
            for gas, gas_radius_a in gas_radii_a.items():
                samples = data["areas_by_gas_m2"][gas]
                measured = sum(samples) / len(samples)
                expected = math.pi * ((atom_radius_a + gas_radius_a) * 1e-10) ** 2
                relative_error = abs(measured - expected) / expected
                if relative_error > 0.01:
                    raise AssertionError(
                        f"single-{element}-atom {gas} area {measured:.8e} differs from "
                        f"analytic area {expected:.8e} by {relative_error:.2%}"
                    )

            ccs_output = tmp_path / "ccs.json"
            subprocess.run([
                str(ccs_executable),
                "--input", str(tmp_path / "species.json"),
                "--output", str(ccs_output),
                "--species", "SingleAtom",
                "--ref-gas", "He",
                "--ref-ccs-A2", "30",
                "--model", "EHSS",
                "--override",
                "--n-orientations", "50",
            ], check=True)
            ccs_by_gas = json.loads(ccs_output.read_text())["species"]["SingleAtom"]["CCS_EHSS"]
            for gas, gas_radius_a in gas_radii_a.items():
                expected_a2 = math.pi * (atom_radius_a + gas_radius_a) ** 2
                relative_error = abs(ccs_by_gas[gas] - expected_a2) / expected_a2
                if relative_error > 1e-10:
                    raise AssertionError(
                        f"ccs_precompute single-{element}-atom {gas} area "
                        f"{ccs_by_gas[gas]:.8e} differs from analytic area "
                        f"{expected_a2:.8e} by {relative_error:.2%}"
                    )


if __name__ == "__main__":
    main()
