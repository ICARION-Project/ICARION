# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Read-only external artifact identity checks; no physics execution."""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from artifact_contract import validate_artifact
from external_field_preflight import verify
from gate_adapter_fixtures import cartesian, provenance_change, rebind, recorded, validator


@pytest.mark.parametrize('case', ['P01', 'P02', 'P03', 'P04', 'N01', 'N02', 'N03', 'N04',
                                  'N05', 'N06', 'N07', 'N08', 'N09', 'N10', 'N11', 'N12'])
def test_replay_prepared_cases(tmp_path, monkeypatch, case):
    methods = ['ring_rz'] * 2 if case == 'N10' else ['ring_rz'] if case == 'N09' else None
    output, mapping, fields = recorded(tmp_path, methods, embed=case in ('P02', 'P03', 'N12'),
                                       skipped=case == 'P03')
    if case == 'P04':
        sub = tmp_path / 'relocated space'
        sub.mkdir()
        target = sub / fields[0].name
        shutil.move(fields[0], target)
        m = json.loads(mapping.read_text())
        m['mapping'][0]['relocated_path'] = str(target.relative_to(tmp_path))
        mapping.write_text(json.dumps(m))
        monkeypatch.chdir(sub)
    elif case == 'N01':
        fields[0].unlink()
    elif case in ('N02', 'N08'):
        with h5py.File(fields[0], 'r+') as f:
            f['Ez'][0, 0, 0] = -3.
    elif case == 'N03':
        m = json.loads(mapping.read_text())
        m['mapping'][0]['expected_sha256'] = 'N/A'
        mapping.write_text(json.dumps(m))
        with h5py.File(output, 'r+') as f:
            f['metadata/reproducibility/input_hash/field_arrays/sha256'][0] = 'N/A'
            f['metadata/reproducibility/input_hash/field_arrays/details/field_0/sha256'][()] = 'N/A'
        rebind(output, mapping)
    elif case == 'N04':
        with h5py.File(output, 'r+') as f:
            del f['metadata/reproducibility/input_hash/field_arrays/sha256']
            f.create_dataset('metadata/reproducibility/input_hash/field_arrays/sha256',
                             data=[], dtype=h5py.string_dtype())
        rebind(output, mapping)
    elif case == 'N05':
        with h5py.File(fields[0], 'r+') as f:
            f.attrs['units_field'] = 'V/mm'
        rebind(output, mapping, fields)
    elif case == 'N06':
        with h5py.File(output, 'r+') as f:
            cfg = json.loads(f['metadata/config/config_json'][()])
            cfg['domains'][0]['fields']['field_array_terms'][0]['field_evaluation_method'] = 'native_fem'
            f['metadata/config/config_json'][()] = json.dumps(cfg)
        m = json.loads(mapping.read_text())
        m['mapping'][0]['provider_bindings'][0]['method'] = 'native_fem'
        mapping.write_text(json.dumps(m))
        rebind(output, mapping)
    elif case == 'N07':
        m = json.loads(mapping.read_text())
        m['mapping'][0]['inventory_entry'] = 'unknown'
        mapping.write_text(json.dumps(m))
    elif case in ('N09', 'N10'):
        def change(c):
            c['fieldsolver']['geometry']['embedded_electrodes'][0]['id'] = 'different-owner'
        provenance_change(fields[0], change, stale=case == 'N09')
        rebind(output, mapping, fields)
    elif case == 'N11':
        with h5py.File(output, 'r+') as f:
            f['metadata/reproducibility/input_blobs/field_arrays/blob_0'] = np.zeros(1, dtype='uint8')
        rebind(output, mapping)
    elif case == 'N12':
        with h5py.File(output, 'r+') as f:
            f['metadata/reproducibility/input_blobs/field_arrays/blob_0'][0] ^= 1
        rebind(output, mapping)
    if case == 'N10':
        # Both artifacts pass individually; only their shared geometry contract differs.
        assert all(validate_artifact(p, 'ring_rz', validator())['status'] == 'PASS' for p in fields)
    if case.startswith('P'):
        assert verify(output, mapping, validator())['status'] == 'PASS'
    else:
        with pytest.raises((OSError, ValueError, KeyError)):
            verify(output, mapping, validator())


def test_cli_receipt_and_no_overwrite(tmp_path):
    output, mapping, _ = recorded(tmp_path)
    receipt = tmp_path / 'receipt.json'
    script = Path(__file__).resolve().parents[1] / 'external_field_preflight.py'
    args = [sys.executable, '-B', str(script), '--trajectory', str(output), '--mapping',
            str(mapping), '--artifact-validator', str(validator()), '--receipt', str(receipt)]
    assert subprocess.run(args, capture_output=True).returncode == 0
    assert json.loads(receipt.read_text())['status'] == 'PASS'
    before = receipt.read_bytes()
    assert subprocess.run(args, capture_output=True).returncode != 0
    assert receipt.read_bytes() == before


def test_nonlocal_artifact_rejected(tmp_path):
    path = tmp_path / 'cart.h5'
    cartesian(path)
    with h5py.File(path, 'r+') as f:
        del f['Ez']
        f['Ez'] = h5py.ExternalLink('unbound.h5', '/Ez')
    with pytest.raises(ValueError):
        validate_artifact(path, 'stored_field', validator())


def test_C02_config_relative_and_legacy_reference(tmp_path):
    output, mapping, fields = recorded(tmp_path)
    with h5py.File(output, 'r+') as f:
        cfg = json.loads(f['metadata/config/config_json'][()])
        cfg['domains'][0]['fields']['field_array_terms'][0]['file'] = fields[0].name
        f['metadata/config/config_json'][()] = json.dumps(cfg)
    rebind(output, mapping)
    assert verify(output, mapping, validator())['status'] == 'PASS'
    # Omitted path_base retains its exact recorded relative reference. The
    # checker never guesses the original cwd or changes runtime semantics.
    with h5py.File(output, 'r+') as f:
        cfg.pop('path_base')
        f['metadata/config/config_json'][()] = json.dumps(cfg)
        f['metadata/reproducibility/input_hash/field_arrays/files'][0] = fields[0].name
        f['metadata/reproducibility/input_hash/field_arrays/details/field_0/filename'][()] = fields[0].name
        f['metadata/reproducibility/input_blobs/field_arrays/blob_0_filename'][()] = fields[0].name
    m = json.loads(mapping.read_text())
    m['mapping'][0]['recorded_filename'] = fields[0].name
    mapping.write_text(json.dumps(m))
    rebind(output, mapping)
    assert verify(output, mapping, validator())['status'] == 'PASS'


@pytest.mark.parametrize('mutation', ['duplicate_mapping', 'missing_mapping', 'unknown_units',
                                     'bad_size', 'malformed_json', 'soft_metadata'])
def test_preflight_additional_negative_contracts(tmp_path, mutation):
    output, mapping, _ = recorded(tmp_path)
    m = json.loads(mapping.read_text())
    if mutation == 'duplicate_mapping':
        m['mapping'].append(m['mapping'][0])
    elif mutation == 'missing_mapping':
        m['mapping'] = []
    elif mutation == 'unknown_units':
        m['mapping'][0]['expected_units']['field'] = 'V/mm'
    elif mutation == 'bad_size':
        m['mapping'][0]['expected_size_bytes'] += 1
    elif mutation == 'soft_metadata':
        with h5py.File(output, 'r+') as f:
            value = f['metadata/config/config_json'][()]
            del f['metadata/config/config_json']
            f['saved_config'] = value
            f['metadata/config/config_json'] = h5py.SoftLink('/saved_config')
        rebind(output, mapping)
        m = json.loads(mapping.read_text())
    mapping.write_text('{broken' if mutation == 'malformed_json' else json.dumps(m))
    with pytest.raises((ValueError, OSError, KeyError)):
        verify(output, mapping, validator())


def test_cli_failure_receipt(tmp_path):
    output, mapping, fields = recorded(tmp_path)
    fields[0].unlink()
    receipt = tmp_path / 'failed-receipt.json'
    script = Path(__file__).resolve().parents[1] / 'external_field_preflight.py'
    args = [sys.executable, '-B', str(script), '--trajectory', str(output), '--mapping',
            str(mapping), '--artifact-validator', str(validator()), '--receipt', str(receipt)]
    assert subprocess.run(args, capture_output=True).returncode == 1
    assert json.loads(receipt.read_text())['status'] == 'FAIL'


def test_receipt_cannot_create_missing_input_artifact(tmp_path):
    output, mapping, fields = recorded(tmp_path)
    fields[0].unlink()
    script = Path(__file__).resolve().parents[1] / 'external_field_preflight.py'
    args = [sys.executable, '-B', str(script), '--trajectory', str(output), '--mapping',
            str(mapping), '--artifact-validator', str(validator()), '--receipt', str(fields[0])]
    assert subprocess.run(args, capture_output=True).returncode != 0
    assert not fields[0].exists()


@pytest.mark.parametrize('kind', ['trajectory', 'mapping', 'validator'])
def test_receipt_reserves_nonexistent_top_level_inputs(tmp_path, kind):
    output, mapping, _ = recorded(tmp_path)
    tool = validator()
    target = {'trajectory': output, 'mapping': mapping,
              'validator': tmp_path / 'missing-validator'}[kind]
    if kind == 'validator':
        tool = target
    else:
        target.unlink()
    script = Path(__file__).resolve().parents[1] / 'external_field_preflight.py'
    args = [sys.executable, '-B', str(script), '--trajectory', str(output), '--mapping',
            str(mapping), '--artifact-validator', str(tool), '--receipt', str(target)]
    assert subprocess.run(args, capture_output=True).returncode != 0
    assert not target.exists()
