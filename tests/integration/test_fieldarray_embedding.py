# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Real simulation regression for opt-in FieldArray payloads (no FEM solves)."""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import h5py
import numpy as np


def text(ds):
    return ds.asstr()[()]


def exercise(root, binary, directory):
    sys.path.insert(0, str(root / "schema"))
    from validator import IcarionConfigValidator
    sys.path.insert(0, str(root / "validation/scripts/physics"))
    from validate_output_diagnostics_e2e import check_embed_cap, summarize_status

    directory.mkdir(parents=True, exist_ok=True)
    field = directory / "field.h5"
    xyz = np.linspace(0, 1, 33)
    shape = (33, 33, 33)
    with h5py.File(field, "w") as h:
        for axis in "xyz":
            h[axis] = xyz
            h[axis].attrs["units"] = "m"
        for name, value in {"Ex": 0.0, "Ey": 0.0, "Ez": -1.0}.items():
            h[name] = np.full(shape, value)
            h[name].attrs["units"] = "V/m"
            h[name].attrs["component"] = name[-1]
        h["phi"] = np.broadcast_to(xyz, shape)
        h["phi"].attrs["units"] = "V"
        h["valid_mask"] = np.ones(shape, dtype=np.uint8)
        h.attrs.update(field_array_format_version="1.0.0", coordinate_system="cartesian",
                       icarion_artifact_type="field_array", icarion_version="test", git_hash="test",
                       validity_semantics="valid_mask=1:usable;0:invalid",
                       invalid_value_semantics="NaN where valid_mask=0",
                       axis_order="x,y,z", storage_order="C", indexing_semantics="field[ix,iy,iz]",
                       electric_field_convention="E=-grad(phi)", units_coordinates="m",
                       units_field="V/m", units_potential="V")
    original = field.read_bytes()
    digest = hashlib.sha256(original).hexdigest()
    other = directory / "other" / "field.h5"
    other.parent.mkdir()
    other.write_bytes(original)
    with h5py.File(other, "r+") as h:
        h["Ez"][...] = -2
    alias = directory / "alias.h5"
    os.link(field, alias)  # Same physical file, different path.
    sim = json.loads((root / "examples/fieldsolver/end_to_end/simulation.json").read_text())
    sim.pop("fieldsolver_preprocessing")
    sim["output"].pop("embed_field_arrays", None)
    sim["species_database"] = str(root / "data/species_database_v1.json")
    sim["reaction_database"] = str(directory / "reactions.json")
    (directory / "reactions.json").write_text('{"reactions": []}')
    sim["physics"]["collision_model"] = "NoCollisions"
    term = sim["domains"][0]["fields"]["field_array_terms"][0]
    term["file"] = str(field)
    validator = IcarionConfigValidator(root / "schema")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    env.pop("ICARION_HDF5_MAX_EMBED_BYTES", None)
    trajectories = []
    sizes = {}
    outputs = []

    for label, setting, limit in (("default", None, None), ("false", False, None),
                                  ("true", True, None), ("false_zero", False, 0),
                                  ("true_below", True, len(original) - 1),
                                  ("true_exact", True, len(original)),
                                  ("true_zero", True, 0), ("duplicates", True, None),
                                  ("no_fields", None, None), ("no_fields_false", False, None),
                                  ("no_fields_true", True, None)):
        cfg = copy.deepcopy(sim)
        if setting is not None:
            cfg["output"]["embed_field_arrays"] = setting
        if label == "duplicates":
            cfg["domains"][0]["fields"]["field_array_terms"] = [
                dict(term, file=str(path), constant_V=0.25)
                for path in (field, field, alias, other)]
        if label.startswith("no_fields"):
            cfg["domains"][0]["fields"] = {}
        cfg["output"].update(folder=str(directory), trajectory_file=label + ".h5")
        valid, errors = validator.validate_config(cfg)
        assert valid, errors
        config = directory / (label + ".json")
        config.write_text(json.dumps(cfg))
        run_env = dict(env)
        if limit is not None:
            run_env["ICARION_HDF5_MAX_EMBED_BYTES"] = str(limit)
        p = subprocess.run([str(binary), str(config)], cwd=directory, env=run_env,
                           capture_output=True, text=True)
        (directory / (label + ".log")).write_text(p.stdout + p.stderr)
        assert p.returncode == 0, p.stdout + p.stderr
        output = directory / (label + ".h5")
        outputs.append(output)
        sizes[label] = output.stat().st_size
        if limit is not None:
            checks = check_embed_cap(output, limit)
            assert summarize_status(checks) == "PASS", checks
        with h5py.File(output) as h:
            assert bool(h["metadata/config/embed_field_arrays"][()]) == bool(setting)
            assert "metadata/config/config_json" in h
            blobs = h["metadata/reproducibility/input_blobs"]
            fields = blobs["field_arrays"]
            if label.startswith("no_fields"):
                assert len(fields) == 0
                continue
            expected = ("disabled_by_config" if not setting else
                        "skipped_size_limit" if limit is not None and limit < len(original)
                        else "embedded")
            assert text(fields["blob_0_status"]) == expected
            assert ("blob_0" in fields) == (expected == "embedded")
            if expected == "embedded":
                assert fields["blob_0"][:].tobytes() == original
            hashes = h["metadata/reproducibility/input_hash/field_arrays"]
            assert hashes["sha256"].asstr()[0] == digest
            details = hashes["details/field_0"]
            assert text(details["filename"]) == str(field)
            assert text(details["resolved_filename"]) == str(field.resolve())
            assert details["size_bytes"][()] == len(original)
            assert text(details["sha256"]) == digest
            assert text(details["field_array_format_version"]) == "1.0.0"
            assert text(details["coordinate_system"]) == "cartesian"
            if label == "duplicates":
                assert fields["blob_0"].id == fields["blob_1"].id == fields["blob_2"].id
                assert fields["blob_3"].id != fields["blob_0"].id
                assert fields["blob_3"][:].tobytes() == other.read_bytes()
                assert hashes["sha256"].asstr()[3] != digest
            elif label in ("default", "false", "true"):
                trajectories.append({k: v[:] for k, v in h["trajectory"].items()
                                     if isinstance(v, h5py.Dataset)})
                for name, path in (("config_json", config),
                                   ("species_db_json", Path(sim["species_database"])),
                                   ("reaction_db_json", Path(sim["reaction_database"]))):
                    assert text(blobs[name + "_status"]) == "embedded"
                    assert text(blobs[name]).encode() == path.read_bytes()
    for candidate in trajectories[1:]:
        assert candidate.keys() == trajectories[0].keys()
        for key in candidate:
            np.testing.assert_array_equal(candidate[key], trajectories[0][key])
    assert sizes["true"] > sizes["default"] + 0.9 * len(original)
    assert sizes["duplicates"] < sizes["true"] + 1.2 * len(original)
    # Schema and runtime reject incorrect option types rather than coercing them.
    for value in (None, 0, 1, "false", [], {}):
        cfg = copy.deepcopy(sim)
        cfg["output"]["embed_field_arrays"] = value
        assert not validator.validate_config(cfg)[0]
        config = directory / "invalid.json"
        config.write_text(json.dumps(cfg))
        p = subprocess.run([str(binary), str(config), "--dry-run"], env=env,
                           capture_output=True, text=True)
        assert p.returncode != 0
        assert "embed_field_arrays" in p.stdout + p.stderr
    # No external links: output remains readable after removing every field alias.
    for path in (field, alias, other):
        path.unlink()
    for output in outputs:
        with h5py.File(output) as h:
            def read_all(_name, obj):
                if isinstance(obj, h5py.Dataset):
                    obj[()]
            h.visititems(read_all)
    report = {"status": "PASS", "field_bytes": len(original), "output_bytes": sizes,
              "trajectory_comparison": "all datasets exactly equal: default/false/true"}
    (directory / "embedding_results.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", type=Path, required=True)
    parser.add_argument("--icarion", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    if args.output_dir:
        exercise(args.repo_root.resolve(), args.icarion.resolve(), args.output_dir.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="icarion embedding ") as directory:
            exercise(args.repo_root.resolve(), args.icarion.resolve(), Path(directory))


if __name__ == "__main__":
    main()
