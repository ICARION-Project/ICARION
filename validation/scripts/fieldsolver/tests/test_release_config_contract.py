# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Public numerical intervals and geometry/run ownership must agree with C++."""
import copy
import json
from pathlib import Path

import jsonschema
import pytest

ROOT = Path(__file__).resolve().parents[4]
SCHEMA = json.loads((ROOT / "schema/fieldsolver.schema.json").read_text())


def config():
    return json.loads((ROOT / "examples/fieldsolver/rotational_segmented.json").read_text())


@pytest.mark.parametrize("backend", ["fem_tet", "rotational_symmetric_fem"])
@pytest.mark.parametrize("value", [0, -0.1, 1, 2])
def test_fem_tolerance_rejected(backend, value):
    data = config()
    data["fieldsolver"]["backend"] = backend
    data["fieldsolver"].setdefault("numerics", {})["tolerance"] = value
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(data, SCHEMA)


@pytest.mark.parametrize("value", [-1, 0, 2, 2.1])
def test_relaxation_rejected(value):
    data = config()
    data["fieldsolver"].setdefault("numerics", {})["relaxation"] = value
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(data, SCHEMA)


@pytest.mark.parametrize("backend", ["rotational_symmetric_fd", "rotational_symmetric_fem", "fem_tet"])
def test_valid_numerics_and_required_run_boundaries(backend):
    data = config()
    solve = data["fieldsolver"]
    solve["backend"] = backend
    solve.setdefault("numerics", {}).update(tolerance=1e-8, relaxation=1.8)
    jsonschema.validate(data, SCHEMA)
    for external in (False, True):
        missing = copy.deepcopy(data)
        del missing["fieldsolver"]["boundaries"]
        if external:
            missing["fieldsolver"]["geometry"] = {"source": "file", "path": "geometry.json"}
        with pytest.raises(jsonschema.ValidationError):
            jsonschema.validate(missing, SCHEMA)
    solve["boundaries"][0].pop("potential_V", None)
    solve["boundaries"][0]["type"] = "dirichlet"
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(data, SCHEMA)


def test_geometry_cannot_supply_electrical_conditions():
    data = config()
    data["fieldsolver"]["geometry"]["boundaries"] = data["fieldsolver"]["boundaries"]
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(data, SCHEMA)


def test_fd_tolerance_is_an_absolute_voltage_update_not_relative():
    data = config()
    data["fieldsolver"].setdefault("numerics", {})["tolerance"] = 2.0
    jsonschema.validate(data, SCHEMA)
