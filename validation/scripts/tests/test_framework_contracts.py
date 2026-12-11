# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Release stabilization schema and field-support compatibility regressions."""

import json
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator, RefResolver

ROOT = Path(__file__).resolve().parents[3]


@pytest.mark.parametrize("model", ["Friction", "HSD", "Langevin", "NoCollisions", "HSS", "GR-HSS", "InteractionPotentialModel"])
def test_schema_and_runtime_ou_support_are_explicit(model):
    schema_path = ROOT / "schema/physics.schema.json"
    schema = json.loads(schema_path.read_text())
    store = {}
    for path in (ROOT / "schema").glob("*.schema.json"):
        local_schema = json.loads(path.read_text())
        store[local_schema["$id"]] = local_schema
    validator = Draft202012Validator(schema, resolver=RefResolver(schema_path.as_uri(), schema, store=store))
    errors = list(validator.iter_errors({"collision_model": model, "enable_ou_thermalization": True}))
    assert bool(errors) == (model != "Friction")
    # HSD/Langevin also lack production deterministic-force wiring.
    non_ou_errors = list(validator.iter_errors({"collision_model": model, "enable_ou_thermalization": False}))
    assert bool(non_ou_errors) == (model in {"HSD", "Langevin"})


def test_legacy_field_methods_do_not_silently_select_native_fem():
    schema = json.loads((ROOT / "schema/fields.schema.json").read_text())
    term_schema = schema["properties"]["field_array_terms"]["items"]
    method_schema = term_schema["properties"]["field_evaluation_method"]
    # Defaults and explicit legacy selectors must retain Cartesian semantics.
    assert method_schema["default"] == "stored_field"
    method_validator = Draft202012Validator(method_schema)
    for method in ("stored_field", "trilinear_phi_gradient", "native_fem", "ring_rz"):
        assert method_validator.is_valid(method)
    assert not method_validator.is_valid("unknown_method")

    # JSON Schema evaluates both enum selectors and conditional const selectors.
    native_rule = next(
        rule for rule in term_schema["allOf"]
        if Draft202012Validator(
            rule["if"]["properties"]["field_evaluation_method"]
        ).is_valid("native_fem")
    )
    native_selector = Draft202012Validator(native_rule["if"])
    validator = Draft202012Validator(schema)
    for method in (None, "stored_field", "trilinear_phi_gradient"):
        term = {"file": "cartesian.h5", "outside_grid_policy": "zero",
                "potential_interpolation": "trilinear"}
        if method is not None:
            term["field_evaluation_method"] = method
        assert not native_selector.is_valid(term)
        assert validator.is_valid({"field_array_terms": [term]})

    native = {"file": "native.h5", "field_evaluation_method": "native_fem"}
    assert native_selector.is_valid(native)
    assert validator.is_valid({"field_array_terms": [native]})
    for legacy_option in ({"outside_grid_policy": "zero"},
                          {"potential_interpolation": "trilinear"}):
        assert not validator.is_valid({"field_array_terms": [native | legacy_option]})
