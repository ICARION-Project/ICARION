#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Generate and verify the analytical FieldArrays used by the examples.

The DC map has Ez=20 V/m: multiplying it by 1 gives a 1 V potential drop
across z=0..0.05 m. The extended map bounds provide numerical support beyond
the cylindrical transport region; they do not represent conductor geometry.
"""

import argparse
from pathlib import Path

import h5py
import numpy as np


# FieldArray v1 contract, also checked by the production loader.
METADATA = {
    'icarion_artifact_type': 'field_array',
    'field_array_format_version': '1.0.0',
    'coordinate_system': 'cartesian',
    'axis_order': 'x,y,z',
    'storage_order': 'C',
    'indexing_semantics': 'field[ix,iy,iz]',
    'electric_field_convention': 'E=-grad(phi)',
    'validity_semantics': 'valid_mask=1:usable;0:invalid',
    'invalid_value_semantics': 'NaN where valid_mask=0',
    'units_coordinates': 'm',
    'units_field': 'V/m',
    'units_potential': 'V',
    'icarion_version': '1.2.0',
    'git_hash': 'unknown',
    'source_backend': 'analytical_example',
}


def analytical_values(kind, x, y, z, field_z=0.0):
    if kind == 'uniform':
        return np.zeros_like(x), np.zeros_like(y), np.full_like(z, field_z), -field_z * z
    if kind == 'linear_gradient':
        return 1000.0 * x, 500.0 * y, np.zeros_like(z), -500.0 * x**2 - 250.0 * y**2
    raise ValueError(f'Unknown analytical field: {kind}')


def write_field(filename, axes, kind, field_z=0.0):
    coordinates = np.meshgrid(*axes, indexing='ij')
    values = analytical_values(kind, *coordinates, field_z)
    with h5py.File(filename, 'w') as file:
        for name, value in METADATA.items():
            file.attrs[name] = value
        file.attrs['example_field_kind'] = kind
        file.attrs['uniform_Ez_V_per_m'] = field_z
        for name, axis in zip(('x', 'y', 'z'), axes):
            file.create_dataset(name, data=axis).attrs['units'] = 'm'
        for name, value in zip(('Ex', 'Ey', 'Ez', 'phi'), values):
            dataset = file.create_dataset(name, data=value)
            dataset.attrs['units'] = 'V' if name == 'phi' else 'V/m'
            if name != 'phi':
                dataset.attrs['component'] = name[1].lower()
        file.create_dataset('valid_mask', data=np.ones(coordinates[0].shape, dtype=np.uint8))
    print(f'Created {filename}: {kind}, Ez={field_z:g} V/m' if kind == 'uniform'
          else f'Created {filename}: Ex=1000*x, Ey=500*y, Ez=0 V/m')


def create_uniform_field(filename, E_value=20.0):
    axes = (np.linspace(-0.005, 0.005, 10), np.linspace(-0.005, 0.005, 10),
            np.linspace(0.0, 0.05, 10))
    write_field(filename, axes, 'uniform', E_value)


def create_linear_gradient(filename):
    axes = tuple(np.linspace(-0.01, 0.01, 15) for _ in range(3))
    write_field(filename, axes, 'linear_gradient')


def create_dc_axial_unit(filename):
    # The reference voltage drop is 1 V over 50 mm, independent of export bounds.
    axes = (np.linspace(-0.015, 0.015, 10), np.linspace(-0.015, 0.015, 10),
            np.linspace(-0.005, 0.055, 20))
    write_field(filename, axes, 'uniform', 20.0)


def verify_field(filename):
    """Check shape, SI units, finite data and the specified analytical solution."""
    try:
        with h5py.File(filename, 'r') as file:
            for name, value in METADATA.items():
                if file.attrs.get(name) != value:
                    raise ValueError(f'Unexpected or missing metadata: {name}')
            axes = [np.asarray(file[name]) for name in ('x', 'y', 'z')]
            for name, axis in zip(('x', 'y', 'z'), axes):
                if (axis.ndim != 1 or axis.size < 2 or not np.all(np.isfinite(axis))
                        or not np.all(np.diff(axis) > 0) or file[name].attrs.get('units') != 'm'):
                    raise ValueError(f'Invalid coordinate axis: {name}')
            shape = tuple(axis.size for axis in axes)
            mask = np.asarray(file['valid_mask'])
            if mask.shape != shape or mask.dtype != np.uint8 or not np.all(mask == 1):
                raise ValueError('Analytical example requires a complete valid mask')
            field_z = float(file.attrs['uniform_Ez_V_per_m'])
            if not np.isfinite(field_z):
                raise ValueError('Nonfinite analytical field amplitude')
            expected = analytical_values(file.attrs['example_field_kind'],
                                         *np.meshgrid(*axes, indexing='ij'), field_z)
            for name, analytical in zip(('Ex', 'Ey', 'Ez', 'phi'), expected):
                value = np.asarray(file[name])
                units = 'V' if name == 'phi' else 'V/m'
                if (value.shape != shape or not np.all(np.isfinite(value))
                        or (name != 'phi' and file[name].attrs.get('component') != name[1].lower())
                        or file[name].attrs.get('units') != units
                        or not np.allclose(value, analytical, rtol=1e-12, atol=1e-12)):
                    raise ValueError(f'Invalid shape, units or analytical values: {name}')
        print(f'Verified {filename}')
        return True
    except (OSError, KeyError, TypeError, ValueError) as error:
        print(f'Field verification failed for {filename}: {error}')
        return False


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=Path(__file__).resolve().parent,
                        help='Writable destination; defaults beside this script')
    args = parser.parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    fields = [('uniform_field.h5', lambda p: create_uniform_field(p, 1000.0)),
              ('linear_gradient.h5', create_linear_gradient),
              ('dc_axial_unit.h5', create_dc_axial_unit)]
    for name, generate in fields:
        path = args.output_dir / name
        generate(path)
        if not verify_field(path):
            return 1
    print('All analytical field arrays verified successfully.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
