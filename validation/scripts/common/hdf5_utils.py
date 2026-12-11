#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""
Shared HDF5 helpers for validation/analysis scripts.

Handles schema changes (species_id_indices) and embedded input blobs
under /metadata/reproducibility/input_blobs.
"""

from __future__ import annotations

import json
from pathlib import Path
import sys

# Validation entry points can run from a build directory or by absolute filename.
_ROOT = Path(__file__).resolve().parents[3]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))
from analysis.trajectory import load_species_history as load_species_ids


def load_config_json(handle):
    """Return embedded config JSON dict if present, else None."""
    path = "/metadata/reproducibility/input_blobs/config_json"
    if path in handle:
        try:
            return json.loads(handle[path][()].decode("utf-8"))
        except Exception:
            return None
    return None


def load_species_db_json(handle):
    """Return embedded species DB JSON dict if present, else None."""
    path = "/metadata/reproducibility/input_blobs/species_db_json"
    if path in handle:
        try:
            return json.loads(handle[path][()].decode("utf-8"))
        except Exception:
            return None
    return None


def load_reaction_db_json(handle):
    """Return embedded reaction DB JSON dict if present, else None."""
    path = "/metadata/reproducibility/input_blobs/reaction_db_json"
    if path in handle:
        try:
            return json.loads(handle[path][()].decode("utf-8"))
        except Exception:
            return None
    return None


