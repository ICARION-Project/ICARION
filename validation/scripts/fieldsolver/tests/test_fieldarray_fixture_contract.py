# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Analytical fixture generation and fail-closed reuse; no FieldSolver invocation."""
import importlib.util
from pathlib import Path

import h5py
import pytest

ROOT = Path(__file__).resolve().parents[4]
SPEC = importlib.util.spec_from_file_location(
    'field_array_fixture', ROOT / 'tests/config/prepare_field_array_fixture.py')
FIXTURE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(FIXTURE)
GENERATOR = ROOT / 'examples/field_arrays/create_example_field_array.py'
CONTRACT = ROOT / 'tests/config/field_array_fixture_contract.json'


def test_repeat_fixture_preserves_exact_identity(tmp_path):
    output = tmp_path / 'nested path with spaces/examples/field_arrays'
    FIXTURE.prepare(GENERATOR, CONTRACT, output)
    before = {p.name: p.read_bytes() for p in output.iterdir()}
    FIXTURE.prepare(GENERATOR, CONTRACT, output)
    assert before == {p.name: p.read_bytes() for p in output.iterdir()}
    with h5py.File(output / 'dc_axial_unit.h5') as file:
        assert file['Ez'].shape == (10, 10, 20)
        assert (file['Ez'][:] == 20.).all()
        assert (file['Ex'][:] == 0.).all() and (file['Ey'][:] == 0.).all()


@pytest.mark.parametrize('corruption', ['field', 'receipt', 'generator', 'missing_receipt'])
def test_fixture_rejects_unverified_reuse(tmp_path, corruption):
    output = tmp_path / 'fixtures'
    FIXTURE.prepare(GENERATOR, CONTRACT, output)
    generator = GENERATOR
    if corruption == 'field':
        with h5py.File(output / 'dc_axial_unit.h5', 'r+') as file:
            file['Ez'][0, 0, 0] = 0.
    elif corruption == 'receipt':
        (output / 'fixture_receipt.json').write_text('{}')
    elif corruption == 'missing_receipt':
        (output / 'fixture_receipt.json').unlink()
    else:
        generator = tmp_path / 'modified_generator.py'
        generator.write_bytes(GENERATOR.read_bytes() + b'\n# modified\n')
    with pytest.raises((ValueError, FileNotFoundError)):
        FIXTURE.prepare(generator, CONTRACT, output)
