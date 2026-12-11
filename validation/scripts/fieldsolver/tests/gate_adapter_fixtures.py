# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Small manufactured metadata/field fixtures, never a solve or trajectory run."""
import hashlib
import json
import os
from pathlib import Path

import h5py
import numpy as np


def validator():
    path = Path(os.environ["ICARION_FIELD_ARTIFACT_VALIDATOR"])
    assert path.is_file(), "Build the explicit provider-validator target first"
    return path


def ring(path, phase=0):
    r = np.array([0, .001, .002, .003, .004, .0044, .0054, .006])
    z = np.array([0, .01, .012, .02, .022, .05])
    geom = {"source": "inline", "type": "rotational_symmetric",
            "domain": dict(r_min_m=0., r_max_m=.006, z_min_m=0., z_max_m=.05),
            "embedded_electrodes": [dict(id=f"r{i}", type="ring", r_min_m=.0044,
                r_max_m=.0054, z_min_m=a, z_max_m=b) for i, (a, b) in
                enumerate([(.01, .012), (.02, .022)])]}
    config = {"fieldsolver": {"backend": "rotational_symmetric_fd", "geometry": geom,
                "boundaries": [{"target": "r0", "type": "dirichlet", "value_V": phase}],
                "numerics": {"grid": {"r_nodes": len(r), "z_nodes": len(z)}}}}
    rr, zz = np.meshgrid(r, z, indexing="ij")
    mask = ~(((rr >= .0044) & (rr <= .0054)) &
             (((zz >= .01) & (zz <= .012)) | ((zz >= .02) & (zz <= .022))))
    phi = rr * rr + zz + phase
    with h5py.File(path, "w") as f:
        f.attrs.update(icarion_artifact_type="rotational_symmetric_field",
            rotational_field_format_version="1.0.0", coordinate_system="cylindrical_rz",
            axis_order="r,z", indexing_semantics="field[ir,iz]", units_coordinates="m",
            units_field="V/m", units_potential="V", electric_field_convention="E=-grad(phi)")
        f["r"], f["z"] = r, z
        f["valid_mask"] = mask.astype("uint8")
        f["solver_phi"] = phi
        f["phi"] = np.where(mask, phi, np.nan)
        f["Er"] = np.where(mask, -2 * rr, np.nan)
        f["Ez"] = np.where(mask, -1., np.nan)
        for name, unit in [("r", "m"), ("z", "m"), ("Er", "V/m"), ("Ez", "V/m"),
                           ("phi", "V"), ("solver_phi", "V")]:
            f[name].attrs["units"] = unit
        g = f.create_group("fieldsolver_provenance")
        g.attrs.update(format_version="1.0.0", physical_model="homogeneous_vacuum_electrostatics")
        data = json.dumps(config).encode()
        d = g.create_dataset("resolved_config", data=np.frombuffer(data, dtype="uint8"))
        d.attrs["sha256"] = hashlib.sha256(data).hexdigest()
    return config


def cartesian(path):
    with h5py.File(path, "w") as f:
        for axis in "xyz":
            f[axis] = [0., 1.]
            f[axis].attrs["units"] = "m"
        shape = (2, 2, 2)
        for k, value in [("Ex", 0.), ("Ey", 0.), ("Ez", -1.)]:
            f[k] = np.full(shape, value)
            f[k].attrs.update(units="V/m", component=k[-1].lower())
        f["phi"] = np.broadcast_to(np.array([0., 1.]), shape)
        f["phi"].attrs["units"] = "V"
        f["valid_mask"] = np.ones(shape, dtype="uint8")
        f.attrs.update(field_array_format_version="1.0.0", coordinate_system="cartesian",
            icarion_artifact_type="field_array", icarion_version="test", git_hash="test", validity_semantics="valid_mask=1:usable;0:invalid",
            invalid_value_semantics="NaN where valid_mask=0", axis_order="x,y,z", storage_order="C",
            indexing_semantics="field[ix,iy,iz]", electric_field_convention="E=-grad(phi)",
            units_coordinates="m", units_field="V/m", units_potential="V")


def provenance_change(path, change, stale=False):
    with h5py.File(path, "r+") as f:
        g = f["fieldsolver_provenance"]
        old = g["resolved_config"].attrs["sha256"]
        config = json.loads(bytes(g["resolved_config"][:]))
        change(config)
        raw = json.dumps(config).encode()
        del g["resolved_config"]
        d = g.create_dataset("resolved_config", data=np.frombuffer(raw, dtype="uint8"))
        d.attrs["sha256"] = old if stale else hashlib.sha256(raw).hexdigest()


def recorded(tmp, methods=None, embed=False, skipped=False):
    methods = methods or ["trilinear_phi_gradient"]
    paths = []
    for i, method in enumerate(methods):
        path = tmp / f"field {i}.h5"
        (ring(path, i) if method == "ring_rz" else cartesian(path))
        paths.append(path)
    cfg = {"path_base": "config", "output": {"embed_field_arrays": embed},
           "domains": [{"fields": {"field_array_terms": [
               {"file": str(p), "field_evaluation_method": method}
               for p, method in zip(paths, methods)]}}]}
    raw = json.dumps(cfg).encode()
    output = tmp / "trajectory.h5"
    with h5py.File(output, "w") as f:
        c = f.create_group("metadata/config")
        c["format_version"] = "2.0.0"
        c["config_json"] = raw.decode()
        c["embed_field_arrays"] = np.uint8(embed)
        repro = f.create_group("metadata/reproducibility")
        repro["git_hash"] = "fixture-only"
        repro["code_version"] = "1.2.0"
        if skipped:
            repro["embed_max_bytes"] = np.uint64(0)
        repro["input_blobs/config_json_filename"] = str(tmp / "config.json")
        hashes = [hashlib.sha256(p.read_bytes()).hexdigest() for p in paths]
        inv = repro.create_group("input_hash/field_arrays")
        inv.create_dataset("files", data=[str(p) for p in paths], dtype=h5py.string_dtype())
        inv.create_dataset("sha256", data=hashes, dtype=h5py.string_dtype())
        for i, (path, digest) in enumerate(zip(paths, hashes)):
            detail = inv.create_group(f"details/field_{i}")
            detail["filename"] = str(path)
            detail["sha256"] = digest
            detail["size_bytes"] = np.uint64(path.stat().st_size)
            for key, value in [("units_coordinates", "m"), ("units_field", "V/m"),
                               ("units_potential", "V")]:
                detail[key] = value
            blobs = repro.require_group("input_blobs/field_arrays")
            blobs[f"blob_{i}_filename"] = str(path)
            blobs[f"blob_{i}_status"] = ("skipped_size_limit" if skipped else "embedded") if embed else "disabled_by_config"
            if embed and not skipped:
                blobs[f"blob_{i}"] = np.frombuffer(path.read_bytes(), dtype="uint8")
    mapping = {"schema_version": 1, "trajectory_h5": {"path": str(output),
               "sha256": hashlib.sha256(output.read_bytes()).hexdigest()},
               "resolved_config_sha256": hashlib.sha256(raw).hexdigest(), "mapping": []}
    for i, path in enumerate(paths):
        mapping["mapping"].append(dict(inventory_entry=f"field_{i}", recorded_filename=str(path),
            required=True, relocated_path=path.name, expected_sha256=hashes[i],
            expected_size_bytes=path.stat().st_size,
            expected_units=dict(coordinates="m", field="V/m", potential="V"),
            provider_bindings=[dict(domain=0, term=i, method=methods[i])]))
    mp = tmp / "relocation.json"
    mp.write_text(json.dumps(mapping))
    return output, mp, paths


def rebind(output, mapping_path, fields=None):
    """Only synthetic fixture identities are rebased to isolate semantic checks."""
    mapping = json.loads(mapping_path.read_text())
    with h5py.File(output, "r+") as f:
        if fields:
            inv = f["metadata/reproducibility/input_hash/field_arrays"]
            for i, path in enumerate(fields):
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                inv["sha256"][i] = digest
                inv[f"details/field_{i}/sha256"][()] = digest
                inv[f"details/field_{i}/size_bytes"][()] = path.stat().st_size
                mapping["mapping"][i]["expected_sha256"] = digest
                mapping["mapping"][i]["expected_size_bytes"] = path.stat().st_size
        raw = f["metadata/config/config_json"][()]
    mapping["resolved_config_sha256"] = hashlib.sha256(raw).hexdigest()
    mapping["trajectory_h5"]["sha256"] = hashlib.sha256(output.read_bytes()).hexdigest()
    mapping_path.write_text(json.dumps(mapping))
