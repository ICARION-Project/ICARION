# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Shared FieldArray v1 semantic contract for validation utilities."""

FIELD_ARRAY_V1_REQUIRED_ATTRS = {
    "icarion_artifact_type": "field_array",
    "field_array_format_version": "1.0.0",
    "coordinate_system": "cartesian",
    "axis_order": "x,y,z",
    "storage_order": "C",
    "indexing_semantics": "field[ix,iy,iz]",
    "electric_field_convention": "E=-grad(phi)",
    "validity_semantics": "valid_mask=1:usable;0:invalid",
    "invalid_value_semantics": "NaN where valid_mask=0",
    "units_coordinates": "m",
    "units_field": "V/m",
    "units_potential": "V",
}

FIELD_ARRAY_V1_DATASET_ATTRS = {
    "x": {"units": "m"},
    "y": {"units": "m"},
    "z": {"units": "m"},
    "Ex": {"units": "V/m", "component": "x"},
    "Ey": {"units": "V/m", "component": "y"},
    "Ez": {"units": "V/m", "component": "z"},
    "phi": {"units": "V"},
}
