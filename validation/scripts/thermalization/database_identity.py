# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Identify actual inputs to the current production HSS / GR-HSS paths.

EHSS is the EnumMapper alias for GR-HSS. PhysicsSetup always constructs strict
GrHssRuntimeData, not the legacy orientation-sample compatibility constructor.
IPM and legacy EHSS sample references are recorded but not required by these
thermalization models. Geometry and explicit GR-HSS precomputes are required.
"""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
LOCAL_DATABASE = ROOT / "data/species_database_v1.json"


def identity(path):
    path = Path(path).resolve()
    if not path.is_file():
        raise ValueError(f"Missing required collision input: {path}")
    return {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def database_provenance(config, database=LOCAL_DATABASE):
    database = Path(database).resolve()
    db = json.loads(database.read_text())
    model = config["physics"]["collision_model"].lower()
    if model not in ("hss", "ehss", "gr-hss", "grhss", "gr_hss"):
        raise ValueError("Thermalization database audit covers HSS and GR-HSS only")
    result = {"database": identity(database), "model": model, "required": [], "unused_legacy_references": []}
    species = {ion.get("id", ion.get("species_id")) for ion in config["ions"]["species"]}
    for name in sorted(species):
        props = db["species"][name]
        if model != "hss":
            if not props.get("geometry_file"):
                raise ValueError(f"Missing required geometry for {name}")
            for key in ("geometry_file", "gr_hss_precompute_file"):
                if props.get(key):
                    result["required"].append({"species": name, "key": key, **identity(database.parent / props[key])})
        for key in ("EHSS_samples_file", "EHSS_offline_samples_file", "ipm_samples_file"):
            if props.get(key):
                path = database.parent / props[key]
                result["unused_legacy_references"].append({"species": name, "key": key,
                    "path": str(path.resolve()), "sha256": identity(path)["sha256"] if path.is_file() else None,
                    "required_by_selected_model": False})
    for key in ("gr_hss_neutral_geometries_file",):
        if config["physics"].get(key) and model != "hss":
            result["required"].append(identity(config["physics"][key]))
    return result
