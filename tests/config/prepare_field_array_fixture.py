# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Materialize the committed analytical DC example in a test-owned directory."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import h5py


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def logical_payload(path):
    with h5py.File(path) as file:
        return {
            'datasets': {
                name: {'shape': list(file[name].shape), 'dtype': file[name].dtype.str,
                       'attributes': dict(file[name].attrs),
                       'sha256': hashlib.sha256(file[name][:].astype(
                           file[name].dtype.newbyteorder('<')).tobytes()).hexdigest()}
                for name in sorted(file)},
            'attributes': {
                name: file.attrs[name].item() if hasattr(file.attrs[name], 'item')
                else file.attrs[name] for name in sorted(file.attrs)}}


def prepare(generator, contract_path, output):
    contract = json.loads(contract_path.read_text())
    if sha256(generator) != contract['generator_sha256']:
        raise ValueError('Analytical example generator identity mismatch')
    # Existing fixtures may be reused only after verifying their complete identity.
    if output.exists():
        artifact = output / 'dc_axial_unit.h5'
        receipt = json.loads((output / 'fixture_receipt.json').read_text())
        expected = {'generator_sha256': sha256(generator),
                    'contract_sha256': sha256(contract_path),
                    'artifact_sha256': sha256(artifact),
                    'logical_payload': logical_payload(artifact)}
        if receipt != expected or expected['logical_payload'] != contract['logical_payload']:
            raise ValueError('Existing analytical fixture identity mismatch')
        return
    output.mkdir(parents=True, exist_ok=False)
    spec = importlib.util.spec_from_file_location('field_array_example_generator', generator)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    artifact = output / 'dc_axial_unit.h5'
    module.create_dc_axial_unit(str(artifact))
    payload = logical_payload(artifact)
    if payload != contract['logical_payload']:
        raise ValueError('Analytical field fixture differs from committed payload contract')
    receipt = {'generator_sha256': sha256(generator), 'contract_sha256': sha256(contract_path),
               'artifact_sha256': sha256(artifact), 'logical_payload': payload}
    with (output / 'fixture_receipt.json').open('x') as stream:
        json.dump(receipt, stream, indent=2, sort_keys=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generator', required=True, type=Path)
    parser.add_argument('--contract', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    args = parser.parse_args()
    prepare(args.generator, args.contract, args.output_dir)


if __name__ == '__main__':
    main()
