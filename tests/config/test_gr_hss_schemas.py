#!/usr/bin/env python3
"""Validate the public GR-HSS config and neutral-geometry schemas."""

import copy
import json
import sys
from pathlib import Path

from jsonschema import Draft202012Validator


def main() -> int:
    repo_root = Path(sys.argv[1]).resolve()
    schema_dir = repo_root / "schema"

    with (schema_dir / "gr-hss-neutral-geometries.schema.json").open(
        encoding="utf-8"
    ) as stream:
        neutral_schema = json.load(stream)
    Draft202012Validator.check_schema(neutral_schema)
    neutral_validator = Draft202012Validator(neutral_schema)

    valid_neutrals = {
        "format": "icarion-gr-hss-neutral-geometries",
        "version": 1,
        "geometries": {
            "N2": {
                "sites": [
                    {"element": "N", "position_A": [-0.55, 0, 0], "mass_u": 14.0067},
                    {"element": "N", "position_A": [0.55, 0, 0], "mass_u": 14.0067},
                ]
            }
        },
    }
    if list(neutral_validator.iter_errors(valid_neutrals)):
        raise AssertionError("valid neutral geometry was rejected")

    invalid_neutrals = copy.deepcopy(valid_neutrals)
    invalid_neutrals["geometries"]["N2"]["sites"][0]["LJ_sigma_A"] = 3.8
    if not list(neutral_validator.iter_errors(invalid_neutrals)):
        raise AssertionError("neutral schema accepted an LJ geometry property")

    sys.path.insert(0, str(schema_dir))
    from validator import IcarionConfigValidator

    validator = IcarionConfigValidator(schema_dir)
    with (repo_root / "examples/ims/ims_output_diagnostics_minimal.json").open(
        encoding="utf-8"
    ) as stream:
        config = json.load(stream)

    config["physics"]["collision_model"] = "GR-HSS"
    config["physics"]["gr_hss"] = {
        "vdw_parameter_set": {"builtin": "mantina-2009"},
        "neutral_geometries_file": "neutral-geometries.json",
    }
    valid, errors = validator.validate_config(config)
    if not valid:
        raise AssertionError(f"valid GR-HSS config rejected: {errors}")

    legacy_config = copy.deepcopy(config)
    legacy_config["physics"]["collision_model"] = "EHSS"
    valid, errors = validator.validate_config(legacy_config)
    if not valid:
        raise AssertionError(f"legacy EHSS alias rejected: {errors}")

    config["physics"]["gr_hss"]["vdw_parameter_set"]["file"] = "radii.json"
    valid, _ = validator.validate_config(config)
    if valid:
        raise AssertionError("schema accepted more than one vdW parameter source")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
