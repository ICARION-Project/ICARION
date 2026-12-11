# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Native-RZ TWIMS gate regression, no solve or propagation."""
import importlib.util
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from artifact_contract import validate_artifact
from gate_adapter_fixtures import cartesian, provenance_change, ring, validator

SCRIPT = Path(__file__).resolve().parents[2] / 'physics/validate_twims_fieldsolver_example.py'
spec = importlib.util.spec_from_file_location('twims_gate_adapter', SCRIPT)
twims = importlib.util.module_from_spec(spec)
spec.loader.exec_module(twims)


def phases(tmp):
    files, configs = [], []
    for i in range(8):
        path, cfg = tmp / f'phase{i}.h5', tmp / f'solve{i}.json'
        cfg.write_text(json.dumps(ring(path, i)))
        files.append(path)
        configs.append(cfg)
    return files, configs


def test_twims_native_eight_phases(tmp_path):
    files, configs = phases(tmp_path)
    receipts = twims.validate_phase_maps(files, validator(), configs)
    assert len({r['sha256'] for r in receipts}) == 8
    assert len({r['geometry_identity'] for r in receipts}) == 1


@pytest.mark.parametrize('mutation', ['shape', 'axis', 'missing', 'mask', 'masked_value',
                                     'solver_phi', 'stale', 'geometry', 'phase_swap',
                                     'duplicate', 'no_validator'])
def test_twims_native_adversarial(tmp_path, mutation):
    files, configs = phases(tmp_path)
    if mutation in ('shape', 'axis', 'mask', 'masked_value', 'solver_phi'):
        with h5py.File(files[0], 'r+') as f:
            if mutation == 'shape':
                del f['Er']
                f['Er'] = np.zeros((2, 2))
            elif mutation == 'axis':
                f['r'][1] = f['r'][0]
            elif mutation == 'mask':
                f['valid_mask'][0, 0] = 2
            elif mutation == 'masked_value':
                arr = f['phi'][:]
                arr[f['valid_mask'][:] == 0] = 0
                f['phi'][...] = arr
            else:
                f['solver_phi'][0, 0] = np.nan
    elif mutation in ('stale', 'geometry'):
        def change(c):
            c['fieldsolver']['geometry']['embedded_electrodes'][0]['id'] = 'different-owner'
        provenance_change(files[0], change, stale=mutation == 'stale')
        if mutation == 'geometry':
            config = json.loads(configs[0].read_text())
            change(config)
            configs[0].write_text(json.dumps(config))
    elif mutation == 'missing':
        files.pop()
    elif mutation == 'phase_swap':
        files[0], files[1] = files[1], files[0]
    elif mutation == 'duplicate':
        files[1] = files[0]
    with pytest.raises((ValueError, OSError, KeyError)):
        twims.validate_phase_maps(files, None if mutation == 'no_validator' else validator(), configs)


def test_cartesian_original_branch(tmp_path):
    path = tmp_path / 'cart.h5'
    cartesian(path)
    assert twims.validate_phase_map(path) is None
    with h5py.File(path, 'r+') as f:
        f['Ez'][0, 0, 0] = np.nan
    with pytest.raises(ValueError):
        twims.validate_phase_map(path)


@pytest.mark.parametrize('mutation', ['missing_solver', 'inside_mask', 'fraction_mask', 'dataset_units'])
def test_more_native_structure_rejections(tmp_path, mutation):
    path = tmp_path / 'ring.h5'
    ring(path)
    with h5py.File(path, 'r+') as f:
        if mutation == 'missing_solver':
            del f['solver_phi']
        elif mutation == 'dataset_units':
            f['Er'].attrs['units'] = 'V/mm'
        elif mutation == 'inside_mask':
            f['valid_mask'][5, 1] = 1
        else:
            mask = f['valid_mask'][:].astype(float)
            mask[0, 0] = .5
            del f['valid_mask']
            f['valid_mask'] = mask
    with pytest.raises((OSError, ValueError, KeyError)):
        validate_artifact(path, 'ring_rz', validator())
