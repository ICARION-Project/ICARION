# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Normalize audited legacy instrument snapshots without changing physical inputs.

The old species_database_path key was ignored: from the runner's repository
working directory FullConfig selected data/species_database_v1.json. Make that
actual selection explicit, rather than activating the ignored external path.
"""

import copy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]


def migrate(config, source, threads):
    result = copy.deepcopy(config)
    intended_threads = result.get("simulation", {}).pop("num_threads", None)
    if intended_threads is not None and (not isinstance(intended_threads, int) or intended_threads <= 0):
        raise ValueError("Invalid legacy thread count")
    if not isinstance(threads, int) or threads <= 0:
        raise ValueError("Explicit positive CLI thread count required")
    result.pop("species_database_path", None)
    if "species_database" not in result:
        result["species_database"] = str(ROOT / "data/species_database_v1.json")
    for key in ("species_database", "reaction_database"):
        if key in result:
            result[key] = str((Path(source).resolve().parent / result[key]).resolve())
            if not Path(result[key]).is_file():
                raise ValueError(f"Missing {key}: {result[key]}")
    if result["physics"].get("collision_model") == "None":
        result["physics"]["collision_model"] = "NoCollisions"
    for index, domain in enumerate(result["domains"]):
        if domain.pop("domain_index", index) != index:
            raise ValueError("Legacy domain_index contradicts actual list order")
        geometry = domain.get('geometry', {})
        if geometry.get('type') == 'cylinder' and domain.get('instrument') == 'IMS':
            if not all(key in geometry for key in ('radius_m', 'length_m')):
                raise ValueError('Cylinder dimensions must be explicit')
            del geometry['type']  # IMS already selects the cylindrical domain.
    return result
