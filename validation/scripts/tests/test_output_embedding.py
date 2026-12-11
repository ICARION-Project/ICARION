# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Actual payload checks for reproducibility input embedding."""

import hashlib
import importlib.util
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'physics/validate_output_diagnostics_e2e.py'
spec = importlib.util.spec_from_file_location('output_embedding_gate', SCRIPT)
gate = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = gate
spec.loader.exec_module(gate)


def fixture(tmp_path, cap=1024, size=16, field=False):
    source = tmp_path / 'source'
    source.write_bytes(b'x' * size)
    output = tmp_path / 'output.h5'
    with h5py.File(output, 'w') as f:
        repro = f.create_group('metadata/reproducibility')
        repro['embed_max_bytes'] = np.uint64(cap)
        hashes = repro.create_group('input_hash')
        blobs = repro.create_group('input_blobs')
        for name, hash_name in [('config_json', 'config_sha256'), ('species_db_json', 'species_db_sha256'),
                                ('reaction_db_json', 'reaction_db_sha256')]:
            configured = name == 'config_json'
            blobs[name + '_filename'] = str(source) if configured else ''
            blobs[name + '_status'] = ('embedded' if size <= cap else 'skipped_size_limit') if configured else 'not_configured'
            hashes[hash_name] = hashlib.sha256(source.read_bytes()).hexdigest() if configured else 'N/A'
        if size <= cap:
            blobs.create_dataset('config_json', data=source.read_bytes(), dtype=h5py.string_dtype())
        hashes.create_dataset('field_arrays/files', data=[str(source)] if field else [], dtype=h5py.string_dtype())
        hashes.create_dataset('field_arrays/sha256', data=[hashlib.sha256(source.read_bytes()).hexdigest()] if field else [],
                              dtype=h5py.string_dtype())
        if field:
            blobs['field_arrays/blob_0_filename'] = str(source)
            blobs['field_arrays/blob_0_status'] = 'embedded' if size <= cap else 'skipped_size_limit'
            if size <= cap:
                blobs['field_arrays/blob_0'] = np.frombuffer(source.read_bytes(), dtype=np.uint8)
    return output, source


@pytest.mark.parametrize('cap,size', [(1024, 16), (1024, 1024), (1024, 1025), (1024, 0), (0, 0), (0, 1)])
def test_real_sizes_and_boundaries(tmp_path, cap, size):
    output, _ = fixture(tmp_path, cap, size, field=True)
    assert gate.summarize_status(gate.check_embed_cap(output, cap)) == 'PASS'


@pytest.mark.parametrize('field', [False, True])
@pytest.mark.parametrize('status', ['embedded', 'skipped_size_limit'])
def test_oversized_payload_cannot_pass_with_status(tmp_path, field, status):
    output, _ = fixture(tmp_path, size=2048, field=field)
    with h5py.File(output, 'a') as f:
        blobs = f['metadata/reproducibility/input_blobs']
        name = 'field_arrays/blob_0' if field else 'config_json'
        del blobs[name + '_status']
        blobs[name + '_status'] = status
        blobs[name] = np.full(2048, 120, dtype=np.uint8) if field else np.bytes_(b'x' * 2048)
    assert gate.summarize_status(gate.check_embed_cap(output, 1024)) == 'FAIL'


@pytest.mark.parametrize('mutation', ['missing_blob', 'false_skip', 'missing_status', 'wrong_hash', 'wrong_bytes', 'unknown_blob'])
def test_contradictory_metadata_rejected(tmp_path, mutation):
    output, _ = fixture(tmp_path)
    with h5py.File(output, 'a') as f:
        blobs = f['metadata/reproducibility/input_blobs']
        if mutation == 'missing_blob':
            del blobs['config_json']
        elif mutation == 'false_skip':
            del blobs['config_json']
            del blobs['config_json_status']
            blobs['config_json_status'] = 'skipped_size_limit'
        elif mutation == 'missing_status':
            del blobs['config_json_status']
        elif mutation == 'wrong_hash':
            hashes = f['metadata/reproducibility/input_hash']
            del hashes['config_sha256']
            hashes['config_sha256'] = '0' * 64
        elif mutation == 'wrong_bytes':
            del blobs['config_json']
            blobs['config_json'] = np.bytes_(b'y' * 16)
        else:
            blobs['unaccounted_blob'] = np.bytes_(b'x' * 2048)
    assert gate.summarize_status(gate.check_embed_cap(output, 1024)) == 'FAIL'


def test_missing_source_status_and_hash(tmp_path):
    output, source = fixture(tmp_path)
    source.unlink()
    assert gate.summarize_status(gate.check_embed_cap(output, 1024)) == 'FAIL'
    with h5py.File(output, 'a') as f:
        blobs = f['metadata/reproducibility/input_blobs']
        del blobs['config_json']
        del blobs['config_json_status']
        blobs['config_json_status'] = 'missing'
        hashes = f['metadata/reproducibility/input_hash']
        del hashes['config_sha256']
        hashes['config_sha256'] = 'N/A'
    assert gate.summarize_status(gate.check_embed_cap(output, 1024)) == 'PASS'


def test_fixed_width_padding_cannot_hide_oversized_blob(tmp_path):
    output, _ = fixture(tmp_path)
    with h5py.File(output, 'a') as f:
        blobs = f['metadata/reproducibility/input_blobs']
        del blobs['config_json']
        blobs.create_dataset('config_json', data=b'x' * 16, dtype='S2048')
    assert gate.summarize_status(gate.check_embed_cap(output, 1024)) == 'FAIL'


@pytest.mark.parametrize('cap', [0, 1024])
def test_disabled_field_keeps_hash_without_payload(tmp_path, cap):
    output, _ = fixture(tmp_path, cap=cap, field=True)
    with h5py.File(output, 'a') as f:
        f['metadata/config/embed_field_arrays'] = np.uint8(0)
        fields = f['metadata/reproducibility/input_blobs/field_arrays']
        if 'blob_0' in fields:
            del fields['blob_0']
        del fields['blob_0_status']
        fields['blob_0_status'] = 'disabled_by_config'
    assert gate.summarize_status(gate.check_embed_cap(output, cap)) == 'PASS'
    with h5py.File(output, 'a') as f:
        fields = f['metadata/reproducibility/input_blobs/field_arrays']
        fields['blob_0'] = np.full(16, 120, dtype=np.uint8)
    assert gate.summarize_status(gate.check_embed_cap(output, cap)) == 'FAIL'


def test_disabled_field_still_requires_exact_hash(tmp_path):
    output, _ = fixture(tmp_path, field=True)
    with h5py.File(output, 'a') as f:
        f['metadata/config/embed_field_arrays'] = np.uint8(0)
        fields = f['metadata/reproducibility/input_blobs/field_arrays']
        del fields['blob_0']
        del fields['blob_0_status']
        fields['blob_0_status'] = 'disabled_by_config'
        f['metadata/reproducibility/input_hash/field_arrays/sha256'][0] = '0' * 64
    assert gate.summarize_status(gate.check_embed_cap(output, 1024)) == 'FAIL'


def test_enabled_field_cannot_claim_disabled(tmp_path):
    output, _ = fixture(tmp_path, field=True)
    with h5py.File(output, 'a') as f:
        f['metadata/config/embed_field_arrays'] = np.uint8(1)
        fields = f['metadata/reproducibility/input_blobs/field_arrays']
        del fields['blob_0']
        del fields['blob_0_status']
        fields['blob_0_status'] = 'disabled_by_config'
    assert gate.summarize_status(gate.check_embed_cap(output, 1024)) == 'FAIL'
